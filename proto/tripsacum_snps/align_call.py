#!/usr/bin/env python3
"""Per gene region: extract each haplotype's in-place copy, align it to the reference region with WFA (2-piece
gap-affine), call variants. One gzip pickle per gene in OUT/genes/.

    align_call.py --genes pilot_genes.tsv --cells rb_presence_cells.tsv --assemblies assemblies_fasta.tsv \
        --fai-dir FAI --gff REF.gff --threads 16 --out OUT

Steps per (gene, haplotype), all cut-offs are first choices:
 1 extract: region = GFF gene span +/- --flank (1 kb) on the reference. Haplotype window = in-place cluster from
   rb_presence_cells.tsv (contig, start, end; no strand given) padded by --pad (3 kb) + the shortfall of the cluster
   against the reference gene sequence length. Orientation: the strand sharing more reference k-mers (k = --k, 21);
   no window or < --min-shared (20) shared k-mers -> not aligned.
 2 align: anchors = k-mers unique in both the region and the window; collinear chain = longest increasing subsequence.
   End anchors = first / last chain anchor followed (preceded) by >= 3 chain anchors within 300 bp on a diagonal
   within 20 bp. Ends are then extended to the outermost exact k-mer match (unique or not) whose diagonal is within
   20 + 5% of the distance from the end anchor. The region between the end anchors is aligned end-to-end with WFA2
   (pywfa, affine2p: match 0, mismatch 4, gap1 open 6 ext 2, gap2 open 24 ext 1; this is minimap2's asm5-like
   scoring; score cap = 0.25 x longer length + |length difference| + 1000, run in BiWFA memory mode). Regions longer
   than --whole-max (30 kb) or whose whole alignment hits the cap are aligned in segments between chain anchors
   >= 1 kb apart, each with its own cap (same formula, + 200 instead of + 1000); a failed segment is not aligned.
   Reference outside the end anchors is not aligned (missing).
 3 call: SNPs (mismatch runs split), indels left-normalised against the reference within the aligned interval;
   indels >= 50 bp become one <DEL>/<INS> event (INS with md5 of the normalised inserted sequence).
"""
import argparse, collections, gzip, os, pickle, sys, time, bisect
from multiprocessing import Pool
from pywfa import WavefrontAligner
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, Fasta, revcomp, read_assemblies, contig_name, call_variants, read_gff, n_positions, subtract_positions

ap = argparse.ArgumentParser()
for x in ("genes", "cells", "assemblies", "fai-dir", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--threads", type=int, default=1); ap.add_argument("--flank", type=int, default=1000)
ap.add_argument("--pad", type=int, default=3000); ap.add_argument("--k", type=int, default=21)
ap.add_argument("--min-shared", type=int, default=20); ap.add_argument("--whole-max", type=int, default=30000)
ap.add_argument("--keep-seq", default="", help="file of genes whose haplotype sequences are stored (MSA set)")
ap.add_argument("--limit", type=int, default=0); ap.add_argument("--norm", choices=("hap", "ref"), default="hap")
a = ap.parse_args()
PEN = dict(distance="affine2p", match=0, mismatch=4, gap_opening=6, gap_extension=2, gap_opening2=24, gap_extension2=1)

genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
if a.limit: genes = genes[:a.limit]
gset = set(genes)
ASM = read_assemblies(a.assemblies); names = [n for n, f in ASM]
GFF = read_gff(a.gff, gset)
cells = collections.defaultdict(dict); glen = {}
with open(a.cells) as f:
    f.readline()
    for l in f:
        x = l.rstrip("\n").split("\t")
        if x[0] in gset:
            cells[x[0]][x[1]] = (x[8], int(x[9]) if x[9] else 0, int(x[10]) if x[10] else 0, float(x[2]))
keep = set(l.split()[0] for l in open(a.keep_seq)) if a.keep_seq else set()

FA = {}
def fasta(n):
    if n not in FA: FA[n] = Fasta(dict(ASM)[n], n, a.fai_dir)
    return FA[n]

def kmers(s, k):
    d = collections.defaultdict(list)
    for i in range(len(s) - k + 1):
        q = s[i:i + k]
        if "N" not in q: d[q].append(i)
    return d

def lis(pairs):
    """Longest chain increasing in both coordinates (pairs sorted by r)."""
    tails = []; tidx = []; prev = [-1] * len(pairs)
    for i, (r, h) in enumerate(pairs):
        j = bisect.bisect_left(tails, h)
        if j == len(tails): tails.append(h); tidx.append(i)
        else: tails[j] = h; tidx[j] = i
        prev[i] = tidx[j - 1] if j > 0 else -1
    out = []; i = tidx[-1] if tidx else -1
    while i >= 0: out.append(pairs[i]); i = prev[i]
    return out[::-1]

def dp_chain(mp, k, look=50, maxgap=5000):
    """minimap2-like chaining of (r, h) anchors sorted by r: score = sum of new matched bases minus a gap cost."""
    import math
    n = len(mp)
    if n == 0: return []
    f = [k] * n; p = [-1] * n
    for i in range(n):
        ri, hi = mp[i]
        for j in range(max(0, i - look), i):
            rj, hj = mp[j]
            dr, dh = ri - rj, hi - hj
            if dr <= 0 or dh <= 0 or dr > maxgap or dh > maxgap: continue
            g = abs(dr - dh); s = f[j] + min(k, dr, dh) - (0.01 * k * g + 0.5 * math.log2(g + 1) if g else 0)
            if s > f[i]: f[i] = s; p[i] = j
    i = max(range(n), key=lambda x: f[x]); out = []
    while i >= 0: out.append(mp[i]); i = p[i]
    return out[::-1]

def wfa(rs, hs, cap):
    al = WavefrontAligner(memory_mode="biwfa", span="end-to-end", max_steps=cap, **PEN)
    res = al(hs, rs)
    if res.status != 0: return None, None
    return al.cigarstring, res.score

def align_one(R, H, k):
    """R region, H oriented window. Returns (blocks [(rs, hs, cigar)], info dict)."""
    kr = kmers(R, k); kh = kmers(H, k)
    pairs = sorted((kr[q][0], kh[q][0]) for q in kr if len(kr[q]) == 1 and len(kh.get(q, ())) == 1)
    ch = lis(pairs)
    info = dict(n_unique=len(pairs), n_chain=len(ch), chain_mode="unique_lis")
    span = (ch[-1][0] - ch[0][0]) if ch else 0
    if len(ch) < 4 or span < 0.5 * len(R):
        # fallback (tandem copies inside the window): k-mers unique in the region, <= 4 hits in the window, DP chain
        mp = sorted((kr[q][0], h) for q in kr if len(kr[q]) == 1 and 1 <= len(kh.get(q, ())) <= 4 for h in kh[q])
        ch2 = dp_chain(mp, k)
        if len(ch2) > len(ch) and (ch2[-1][0] - ch2[0][0]) > span: ch = ch2; info.update(n_chain=len(ch), chain_mode="multi_dp")
    if len(ch) < 4: return [], dict(info, status="no_chain")
    def supported(i, step):
        r0, h0 = ch[i]; n = 0; j = i + step
        while 0 <= j < len(ch) and abs(ch[j][0] - r0) <= 300:
            if abs((ch[j][1] - ch[j][0]) - (h0 - r0)) <= 20: n += 1
            j += step
        return n >= 3
    i0 = next((i for i in range(len(ch)) if supported(i, 1)), None)
    i1 = next((i for i in range(len(ch) - 1, -1, -1) if supported(i, -1)), None)
    if i0 is None or i1 is None or i1 <= i0: return [], dict(info, status="no_end_anchor")
    (r0, h0), (r1, h1) = ch[i0], ch[i1]
    # extend ends with exact (possibly repeated) k-mer matches on a near diagonal
    # (the hit with the diagonal nearest the end anchor's, so a microsatellite does not shift it)
    d0 = h0 - r0
    for r in range(0, r0):
        hs = [hh for hh in kh.get(R[r:r + k], ()) if hh < h0 and abs((hh - r) - d0) <= 20 + 0.05 * (r0 - r)]
        if hs: r0, h0 = r, min(hs, key=lambda hh: abs((hh - r) - d0)); break
    d1 = h1 - r1
    for r in range(len(R) - k, r1, -1):
        hs = [hh for hh in kh.get(R[r:r + k], ()) if hh > h1 and abs((hh - r) - d1) <= 20 + 0.05 * (r - r1)]
        if hs: r1, h1 = r, min(hs, key=lambda hh: abs((hh - r) - d1)); break
    re_, he = r1 + k, h1 + k
    chain = [(r0, h0)] + [p for p in ch[i0:i1 + 1] if r0 < p[0] and p[0] + k <= re_ and h0 < p[1] and p[1] + k <= he and p != (r0, h0)]
    Lr, Lh = re_ - r0, he - h0
    info.update(r0=r0, r1=re_, h0=h0, h1=he)
    if max(Lr, Lh) <= a.whole_max:
        cap = int(0.25 * max(Lr, Lh)) + abs(Lr - Lh) + 1000
        cig, sc = wfa(R[r0:re_], H[h0:he], cap)
        if cig is not None: return [(r0, h0, cig)], dict(info, status="aligned", mode="whole", score=sc)
    # segmental fallback
    bps = [(r0, h0)]
    for p in chain[1:]:
        if p[0] - bps[-1][0] >= 1000 and p[1] > bps[-1][1]: bps.append(p)
    bps.append((re_, he)) if (re_ - bps[-1][0]) > 0 else None
    blocks = []; nfail = 0
    for (ra, ha), (rb, hb) in zip(bps[:-1], bps[1:]):
        lr, lh = rb - ra, hb - ha
        if lh <= 0: nfail += 1; continue
        cap = int(0.25 * max(lr, lh)) + abs(lr - lh) + 200
        cig, sc = wfa(R[ra:rb], H[ha:hb], cap)
        if cig is None: nfail += 1
        else: blocks.append((ra, ha, cig))
    st = "aligned" if nfail == 0 else ("partial" if blocks else "capped")
    return blocks, dict(info, status=st, mode="segments", n_seg=len(bps) - 1, n_seg_failed=nfail)

def block_end(rs, hs, cig):
    from common import parse_cigar
    r, h = rs, hs
    for n, op in parse_cigar(cig):
        if op in "=XMD": r += n
        if op in "=XMI": h += n
    return r, h

def do_gene(g):
    t = {"extract": 0.0, "align": 0.0, "call": 0.0}
    t0 = time.perf_counter()
    d = GFF[g]; chrom = d["chrom"]; R0 = max(0, d["start0"] - a.flank); R1 = d["end"] + a.flank
    rf = fasta(REF); R = rf.fetch(contig_name(rf, REF, chrom), R0, R1); R1 = R0 + len(R)
    t["extract"] += time.perf_counter() - t0
    kref = None; gene_len = d["end"] - d["start0"] + 300            # genes_ref.fa sequence = gene +/- 150 bp
    out = dict(gene=g, chrom=chrom, R0=R0, R1=R1, ref=R, strand=d["strand"], haps={})
    for n in names:
        t0 = time.perf_counter(); c = cells[g].get(n)
        rec = dict(status="no_cluster", blocks=[], variants=[], intervals=[])
        if c is None or not c[0]:
            out["haps"][n] = rec; t["extract"] += time.perf_counter() - t0; continue
        ctg, cs, ce, cip = c; f = fasta(n); cn = contig_name(f, n, ctg.split("_")[-1])
        short = max(0, gene_len - (ce - cs)); ws = max(0, cs - a.pad - short); we = min(f.length(cn), ce + a.pad + short)
        W = f.fetch(cn, ws, we)
        if kref is None:
            kref = set(R[i:i + a.k] for i in range(0, len(R) - a.k + 1))
        fw = sum(1 for i in range(0, len(W) - a.k + 1, 4) if W[i:i + a.k] in kref)
        Wr = revcomp(W); rv = sum(1 for i in range(0, len(Wr) - a.k + 1, 4) if Wr[i:i + a.k] in kref)
        strand = "+" if fw >= rv else "-"; H = W if strand == "+" else Wr
        rec.update(contig=cn, ws=ws, we=we, strand=strand, cov_in_place=cip, shared_kmers_step4=max(fw, rv))
        t["extract"] += time.perf_counter() - t0
        if max(fw, rv) < a.min_shared / 4:
            rec["status"] = "no_anchor"; out["haps"][n] = rec; continue
        t0 = time.perf_counter()
        blocks, info = align_one(R, H, a.k); rec.update(info)
        t["align"] += time.perf_counter() - t0
        t0 = time.perf_counter()
        ivs = []
        for rs, hs, cig in blocks:
            re_, he = block_end(rs, hs, cig)
            if ivs and ivs[-1][1] == rs: ivs[-1][1] = re_
            else: ivs.append([rs, re_])
        starts = [x[0] for x in ivs]
        bound = lambda r: ivs[bisect.bisect_right(starts, r) - 1][0]
        var = call_variants(R, H, blocks, bound, a.norm)
        npos = n_positions(R, H, blocks)
        if npos:   # N in either sequence: those reference positions are missing, variants touching them dropped
            ns = set(npos)
            var = [v for v in var if "N" not in v[1] + v[2] + v[6] and not any(q in ns for q in range(v[0], v[0] + len(v[1]) + 1))]
            ivs = subtract_positions([tuple(x) for x in ivs], npos)
        rec["n_masked"] = len(set(npos))
        rec["intervals"] = [(R0 + s, R0 + e) for s, e in ivs]
        rec["variants"] = [(R0 + p, rr, aa, ty, ln, hs_, sq) for p, rr, aa, ty, ln, hs_, sq in var]
        rec["blocks"] = blocks
        if g in keep: rec["hapseq"] = H
        else:  # keep only what later metrics need: aligned window sequence is cheap to re-fetch
            rec["hapseq"] = H if len(blocks) else ""
        t["call"] += time.perf_counter() - t0
        out["haps"][n] = rec
    out["times"] = t
    with gzip.open(os.path.join(a.out, "genes", g + ".pkl.gz"), "wb", compresslevel=1) as o: pickle.dump(out, o)
    return g, t, R1 - R0

if __name__ == "__main__":
    os.makedirs(os.path.join(a.out, "genes"), exist_ok=True)
    T0 = time.time(); tot = collections.Counter(); bases = 0; n = 0
    with Pool(a.threads) as pool:
        for g, t, L in pool.imap_unordered(do_gene, genes, chunksize=1):
            tot.update(t); bases += L; n += 1
            if n % 100 == 0: print(f"{n} genes {time.time() - T0:.0f}s", file=sys.stderr, flush=True)
    wall = time.time() - T0
    with open(os.path.join(a.out, f"timing_align_call_t{a.threads}.tsv"), "w") as o:
        o.write("threads\tgenes\tref_bases\twall_s\textract_cpu_s\talign_cpu_s\tcall_cpu_s\n")
        o.write(f"{a.threads}\t{n}\t{bases}\t{wall:.1f}\t{tot['extract']:.1f}\t{tot['align']:.1f}\t{tot['call']:.1f}\n")
    print(f"done {n} genes, {bases} reference bases, wall {wall:.1f}s; per-step summed seconds {dict(tot)}", file=sys.stderr)
