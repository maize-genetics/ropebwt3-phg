#!/usr/bin/env python
"""Genic prescreen for places where a forced (AnchorWave-style) alignment of an assembly to B73 would show runs of
consecutive / near-consecutive SNPs, using only the fast asmqc caller's gVCF (ropebwt3 asmqc-fa / asmqc-idx --gvcf).

Inputs: one asmqc gVCF (bgzipped + indexed) for one assembly vs B73, the B73 GFF3. Optional: the asmqc --chains TSV
(context for unaligned bases), the awscore_runs binary (quick forced-alignment ESTIMATE for replacements), a peaks
BED/TSV (e.g. PlantCAD score peaks) to overlap.

Outputs (OUT = --out-prefix):
  OUT.intervals.tsv     flagged intervals in B73 coordinates (0-based start, end exclusive, like BED)
  OUT.genes.tsv         per-gene summary and ranking score
  OUT.pred_snps.tsv.gz  B73 positions of the SNPs the quick forced alignment predicts inside replacements (estimates)
  OUT.peaks.tsv         (with --peaks) every peak with the flagged classes / genes it overlaps
  OUT.summary.json      counts, settings, run time
See README.md for the classes and columns.
"""
import argparse, gzip, json, os, re, resource, subprocess, sys, tempfile, time
from bisect import bisect_left
import numpy as np

# per-base states of genic B73 bases in the asmqc gVCF
MISSING, REF, SNP, DEL, REP = 0, 1, 2, 3, 4
# annotation codes (highest priority wins)
A_NONE, A_FLANK, A_INTRON, A_UTR, A_CDS = 0, 1, 2, 3, 4
TS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


# ---------------------------------------------------------------- annotation
def parse_gff(path, biotypes, chroms):
    """genes: id -> dict(chrom,start,end,strand,name,biotype); cds/exon intervals per gene (1-based inclusive)."""
    genes, rna2gene, cds, exon = {}, {}, {}, {}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for l in fh:
            if l[0] == "#":
                continue
            f = l.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in chroms:
                continue
            attr = " ".join(f[8:])          # some NCBI GFFs carry tabs inside column 9
            kv = dict(x.split("=", 1) for x in attr.split(";") if "=" in x)
            t = f[2]
            if t == "gene":
                bt = kv.get("gene_biotype", kv.get("biotype", "protein_coding"))
                if biotypes and bt not in biotypes:
                    continue
                gid = kv.get("ID", "")
                genes[gid] = dict(chrom=f[0], start=int(f[3]), end=int(f[4]), strand=f[6], biotype=bt,
                                  name=kv.get("Name", kv.get("gene", gid)).split(" ")[0])
            elif t in ("mRNA", "transcript", "lnc_RNA") and "Parent" in kv:
                rna2gene[kv["ID"]] = kv["Parent"]
            elif t in ("CDS", "exon", "five_prime_UTR", "three_prime_UTR", "UTR") and "Parent" in kv:
                # UTR features count as exon (Phytozome GFFs carry CDS + UTR rows but no exon rows)
                (cds if t == "CDS" else exon).setdefault(kv["Parent"], []).append((int(f[3]), int(f[4])))
    gcds, gexon = {}, {}
    for d, out in ((cds, gcds), (exon, gexon)):
        for p, iv in d.items():
            g = rna2gene.get(p, p)
            if g in genes:
                out.setdefault(g, []).extend(iv)
    return genes, gcds, gexon


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


class Space:
    """Compressed coordinate space over sorted, merged 1-based inclusive intervals of one chromosome."""
    def __init__(self, ivs):
        self.S = np.array([a for a, _ in ivs], np.int64)
        self.E = np.array([b for _, b in ivs], np.int64)
        L = self.E - self.S + 1
        self.off = np.concatenate([[0], np.cumsum(L)])[:-1] if len(ivs) else np.zeros(0, np.int64)
        self.n = int(L.sum()) if len(ivs) else 0
        self.Sl, self.El = self.S.tolist(), self.E.tolist()
        self.offl = self.off.tolist()

    def idx(self, pos):
        pos = np.asarray(pos, np.int64)
        if self.S.size == 0:
            return np.full(pos.shape, -1, np.int64)
        k = np.searchsorted(self.S, pos, "right") - 1
        kc = np.clip(k, 0, None)
        ok = (k >= 0) & (pos <= self.E[kc])
        return np.where(ok, self.off[kc] + pos - self.S[kc], -1)

    def pos(self, i):
        i = np.asarray(i, np.int64)
        k = np.searchsorted(self.off, i, "right") - 1
        return self.S[k] + i - self.off[k]

    def spans(self, s, e):
        """(i0, i1) half-open index ranges covering genomic [s, e]."""
        k = bisect_left(self.El, s)
        out = []
        while k < len(self.Sl) and self.Sl[k] <= e:
            a, b = max(s, self.Sl[k]), min(e, self.El[k])
            out.append((self.offl[k] + a - self.Sl[k], self.offl[k] + b - self.Sl[k] + 1))
            k += 1
        return out

    def paint(self, arr, s, e, v):
        for i0, i1 in self.spans(s, e):
            arr[i0:i1] = v


def runs_of(mask):
    """half-open [a, b) index runs where mask is True."""
    if mask.size == 0:
        return np.zeros((0, 2), np.int64)
    m = np.zeros(mask.size + 2, np.int8); m[1:-1] = mask
    d = np.diff(m)
    return np.stack([np.flatnonzero(d == 1), np.flatnonzero(d == -1)], 1)


def split_runs_at_gaps(sp, runs):
    """split index runs where they cross a region boundary (genomic discontinuity)."""
    out = []
    for a, b in runs:
        a, b = int(a), int(b)
        k = bisect_left(sp.offl, a + 1)
        prev = a
        while k < len(sp.offl) and sp.offl[k] < b:
            out.append((prev, sp.offl[k])); prev = sp.offl[k]; k += 1
        out.append((prev, b))
    return out


def dense_windows(pos, k, w):
    """merged genomic intervals [first, last] covering every window of k SNPs spanning < w bp (sorted pos)."""
    pos = np.asarray(pos, np.int64)
    if pos.size < k:
        return []
    span = pos[k - 1:] - pos[:pos.size - k + 1]
    st = np.flatnonzero(span < w)
    out = []
    for i in st:
        s, e = int(pos[i]), int(pos[i + k - 1])
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def consecutive_runs(pos, maxgap, minlen):
    """maximal SNP runs where neighbouring SNPs are <= maxgap non-SNP bases apart, with >= minlen SNPs."""
    pos = np.asarray(pos, np.int64)
    if pos.size < minlen:
        return []
    brk = np.flatnonzero(np.diff(pos) > maxgap + 1)
    starts = np.concatenate([[0], brk + 1]); ends = np.concatenate([brk, [pos.size - 1]])
    return [[int(pos[a]), int(pos[b])] for a, b in zip(starts, ends) if b - a + 1 >= minlen]


def max_in_window(pos, w):
    """for sorted positions: max number of points within any window of w bp."""
    pos = np.asarray(pos, np.int64)
    if pos.size == 0:
        return 0
    j = np.searchsorted(pos, pos + w, "left")
    return int((j - np.arange(pos.size)).max())


def longest_consecutive(pos, maxgap=2):
    pos = np.asarray(pos, np.int64)
    if pos.size == 0:
        return 0
    brk = np.flatnonzero(np.diff(pos) > maxgap + 1)
    starts = np.concatenate([[0], brk + 1]); ends = np.concatenate([brk, [pos.size - 1]])
    return int((ends - starts + 1).max())


def parse_cluster_settings(s):
    out = []
    for x in s.split(","):
        k, w = x.split(":")
        out.append((int(k), int(w)))
    return out


def genic_regions(genes, gcds, mode, flank):
    """per gene list of (s, e) of its 'genic' bases, and per chrom merged union."""
    per_gene = {}
    for g, d in genes.items():
        if mode == "cds":
            iv = merge(gcds.get(g, []))
        else:
            fl = flank if mode == "flank" else 0
            iv = [[max(1, d["start"] - fl), d["end"] + fl]]
        if iv:
            per_gene[g] = [tuple(x) for x in iv]
    by = {}
    for g, iv in per_gene.items():
        by.setdefault(genes[g]["chrom"], []).extend(iv)
    return per_gene, {c: merge(v) for c, v in by.items()}


# ---------------------------------------------------------------- gVCF reading
def query(bcftools, gvcf, chrom, regions, fmt, pad, extra=()):
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
        for s, e in merge([[max(1, s - pad), e + pad] for s, e in regions]):
            tf.write(f"{chrom}\t{s - 1}\t{e}\n")
        bed = tf.name
    try:
        p = subprocess.Popen([bcftools, "query", "--regions-overlap", "1", "-R", bed, *extra, "-f", fmt, gvcf],
                             stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        last = -1
        for l in p.stdout:
            f = l.rstrip("\n").split("\t")
            pos = int(f[0])
            if pos <= last:              # a long record overlapping two regions is reported once per region
                continue
            last = pos
            yield f
        p.wait()
        if p.returncode:
            raise SystemExit(f"bcftools query failed on {gvcf} {chrom}")
    finally:
        os.unlink(bed)


def read_asmqc(bcftools, gvcf, chrom, sp, regions, pad):
    """paint per-base states over the compressed genic space; return events."""
    st = np.zeros(sp.n, np.uint8)
    inv = np.zeros(sp.n, bool)
    snps, reps, dels, ins = [], [], [], []      # snps (pos, ref, alt); reps (s, e, delseq, insseq); dels (s, e); ins (pos, len)
    pend = None                                  # pending deletion: [s, e, seq, inv]
    pins = None                                  # pending insertion: [pos, inserted seq, inv]
    fmt = r"%POS\t%REF\t%ALT{0}\t%INFO/END\t%INFO/INV\n"

    def flush():
        nonlocal pend, pins
        if pend:
            dels.append((pend[0], pend[1])); sp.paint(st, pend[0], pend[1], DEL)
            if pend[3]: sp.paint(inv, pend[0], pend[1], True)
        if pins:
            ins.append((pins[0], len(pins[1])))
        pend = None; pins = None

    for p, r, a, e, iv in query(bcftools, gvcf, chrom, regions, fmt, pad):
        p = int(p); isinv = iv not in (".", "0", "")
        if a == "<NON_REF>":
            flush()
            end = int(e) if e != "." else p
            sp.paint(st, p, end, REF)
            if isinv: sp.paint(inv, p, end, True)
            continue
        if a in (".", "*"):
            flush(); continue
        lr, la = len(r), len(a)
        if pend and p == pend[1] + 1 and lr == 1 and (la > 1 or a != r):
            # deletion followed by an insertion / replacement-tail / mismatch at the next base = one replacement
            if a[0] != r or la == 1:
                s, eend, dseq, iseq = pend[0], p, pend[2] + r, a
            else:
                s, eend, dseq, iseq = pend[0], pend[1], pend[2], a[1:]
                sp.paint(st, p, p, REF)
            reps.append((s, eend, dseq, iseq)); sp.paint(st, s, eend, REP)
            if isinv or pend[3]: sp.paint(inv, s, eend, True)
            pend = None
            continue
        if pins and p == pins[0] + 1 and lr > 1 and la == 1 and r[0] == a:
            # insertion followed by a deletion starting at the next base = one replacement (asmqc writes the two
            # halves of a replacement in either order)
            s, eend = p + 1, p + lr - 1
            sp.paint(st, p, p, REF)
            reps.append((s, eend, r[1:], pins[1])); sp.paint(st, s, eend, REP)
            if isinv or pins[2]: sp.paint(inv, s, eend, True)
            pins = None
            continue
        flush()
        if lr == 1 and la == 1:
            snps.append(p); sp.paint(st, p, p, SNP)
        elif lr > 1 and la == 1 and r[0] == a:
            sp.paint(st, p, p, REF)
            pend = [p + 1, p + lr - 1, r[1:], isinv]
        elif lr == 1 and la > 1 and a[0] == r:
            sp.paint(st, p, p, REF); pins = [p, a[1:], isinv]
        elif lr == 1 and la > 1:                # one replaced base carrying the inserted sequence
            reps.append((p, p, r, a)); sp.paint(st, p, p, REP)
        else:                                   # complex (not produced by asmqc; keep as replacement)
            reps.append((p, p + lr - 1, r, a)); sp.paint(st, p, p + lr - 1, REP)
        if isinv:
            sp.paint(inv, p, p + max(0, lr - 1), True)
    flush()
    return st, inv, snps, reps, dels, ins


def read_chains(path, chrom, ref_prefix):
    """non-syntenic chain intervals (B73 1-based) by class: other_chr, scaffold, syn_inv."""
    out = {}
    if not path:
        return out
    want = {chrom, f"{ref_prefix}_{chrom}"}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if f[ix["ref_seq"]] not in want:
                continue
            c = f[ix["class"]]
            if c == "syn":
                continue
            out.setdefault(c, []).append((int(f[ix["ref_start"]]) + 1, int(f[ix["ref_end"]])))
    return {c: merge(v) for c, v in out.items()}


def cover_frac(ivs, s, e):
    if not ivs:
        return 0.0
    k = bisect_left([b for _, b in ivs], s)
    tot = 0
    while k < len(ivs) and ivs[k][0] <= e:
        tot += min(e, ivs[k][1]) - max(s, ivs[k][0]) + 1; k += 1
    return tot / (e - s + 1)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gvcf", required=True, help="asmqc gVCF (.g.vcf.gz + .csi/.tbi)")
    ap.add_argument("--gff", help="B73 GFF3 (gene / mRNA / CDS / exon). Optional: without it the whole genome is screened "
                    "and only intervals + per-window summary are written")
    ap.add_argument("--window", type=int, default=1000000, help="window size of the per-window summary (OUT.windows.tsv)")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--genic", choices=["gene", "cds", "flank"], default="gene",
                    help="gene = whole gene body (default); cds = CDS only; flank = gene body +- --flank bp")
    ap.add_argument("--flank", type=int, default=1000)
    ap.add_argument("--biotypes", default="protein_coding", help="comma list of gene_biotype values; 'all' = every gene")
    ap.add_argument("--chroms", default=",".join(f"chr{i}" for i in range(1, 11)),
                    help="reference sequences to screen: comma list, 'all' (every ##contig of the gVCF, header order), "
                         "'covered' (every contig with at least one gVCF record) or @FILE (one name per line) "
                         "[chr1..chr10, maize B73]")
    ap.add_argument("--chains", help="asmqc --chains TSV of the same run (optional; marks unaligned bases placed elsewhere)")
    ap.add_argument("--ref-prefix", default="B73")
    ap.add_argument("--similar-ratio", type=float, default=0.5,
                    help="replacement is 'similar length' when min(del,ins)/max(del,ins) >= this (0.5 = window 0.5-2)")
    ap.add_argument("--near-ins", default="200,2000,20000",
                    help="windows (bp each side) around a deletion/replacement in which inserted assembly bp are counted "
                         "(replacements: their own insert excluded)")
    ap.add_argument("--clusters", default="10:100,5:10,8:20", help="SNP-cluster settings k:w (k SNPs within w bp)")
    ap.add_argument("--awscore", help="awscore_runs binary; enables the forced-alignment estimate for replacements")
    ap.add_argument("--est-max-len", type=int, default=5000, help="estimate only replacements with both sides <= this")
    ap.add_argument("--peaks", help="BED/TSV of peaks: chrom, start (0-based), end[, name, ...]; '#' header lines skipped")
    ap.add_argument("--score-classes", default="replacement_similar_length,snp_cluster",
                    help="classes whose genic bp make up the gene score")
    ap.add_argument("--bcftools", default="bcftools")
    ap.add_argument("--whole-genome", action="store_true",
                    help="with --gff: screen whole chromosomes (like no --gff) but still annotate intervals with genes "
                         "and write OUT.genes.tsv (genes column of intervals/BED filled; genic_bp = screened bp)")
    ap.add_argument("--bed", action="store_true",
                    help="also write OUT.flagged.bed: the recommended flag set (snp_cluster meeting --bed-cluster, "
                         "deletion / replacement_* with reference length >= --bed-min-indel)")
    ap.add_argument("--bed-min-indel", type=int, default=10, help="min reference bp of a flagged deletion/replacement [10]")
    ap.add_argument("--bed-cluster", default="5in10", help="snp_cluster setting (label in settings_met) to flag [5in10]")
    ap.add_argument("--line-name", help="line label written into OUT.flagged.bed [gVCF sample name, else file name]")
    ap.add_argument("--ref-name", help="reference label written into OUT.flagged.bed [--ref-prefix]")
    a = ap.parse_args()
    t0 = time.time()
    chroms = resolve_chroms(a.chroms, a.bcftools, a.gvcf)
    if a.bed and a.bed_cluster not in {f"{k}in{w}" for k, w in parse_cluster_settings(a.clusters)}:
        sys.exit(f"--bed-cluster {a.bed_cluster} is not one of the --clusters settings ({a.clusters})")
    biot = None if a.biotypes == "all" else set(a.biotypes.split(","))
    clusters = parse_cluster_settings(a.clusters)
    kmax_w = max(w for _, w in clusters)
    near_w = [int(x) for x in a.near_ins.split(",")]

    if a.gff:
        genes, gcds, gexon = parse_gff(a.gff, biot, set(chroms))
        per_gene, regions = genic_regions(genes, gcds, a.genic, a.flank)
        print(f"{len(genes)} genes loaded from {a.gff} ({len(per_gene)} with genic bases)", file=sys.stderr)
    else:
        genes, gcds, gexon, per_gene = {}, {}, {}, {}
    if not a.gff or a.whole_genome:         # genome-wide: whole reference chromosomes from the gVCF header
        hdr = subprocess.run([a.bcftools, "view", "-h", a.gvcf], capture_output=True, text=True, check=True).stdout
        clen = {m.group(1): int(m.group(2)) for m in re.finditer(r"##contig=<ID=([^,>]+),length=(\d+)", hdr)}
        regions = {c: [[1, clen[c]]] for c in chroms if c in clen}
        if not a.gff:
            a.genic = "genome"
    win_rows = []
    WCLS = ["replacement_similar_length", "replacement_other", "deletion", "unaligned", "inverted_aligned", "snp_cluster"]
    score_classes = set(a.score_classes.split(","))

    iv_rows, gene_rows, pred_rows = [], [], []
    counts = {}
    iid = 0
    for chrom in chroms:
        reg = regions.get(chrom, [])
        if not reg:
            continue
        sp = Space(reg)
        # feature annotation over the genic space
        ann = np.full(sp.n, A_NONE, np.uint8)
        cg = [g for g in per_gene if genes[g]["chrom"] == chrom]
        for g in cg:
            d = genes[g]
            if a.genic == "flank":
                sp.paint(ann, max(1, d["start"] - a.flank), d["end"] + a.flank, A_FLANK)
        for g in cg:
            d = genes[g]
            for i0, i1 in sp.spans(d["start"], d["end"]):
                ann[i0:i1] = np.maximum(ann[i0:i1], A_INTRON)
            for s, e in gexon.get(g, []):
                for i0, i1 in sp.spans(s, e):
                    ann[i0:i1] = np.maximum(ann[i0:i1], A_UTR)
            for s, e in gcds.get(g, []):
                for i0, i1 in sp.spans(s, e):
                    ann[i0:i1] = A_CDS
        if a.genic == "cds":
            ann[:] = A_CDS
        if a.genic == "genome":
            ann[:] = A_NONE
        gene_at = {}  # interval -> genes lookup via sorted gene spans
        gs = sorted((min(s for s, _ in per_gene[g]), max(e for _, e in per_gene[g]), g) for g in cg)
        gS = np.array([x[0] for x in gs]); gE = np.array([x[1] for x in gs]); gEmax = np.maximum.accumulate(gE)

        def genes_over(s, e):
            j = int(np.searchsorted(gS, e, "right"))
            i = int(np.searchsorted(gEmax, s, "left"))
            return [gs[k][2] for k in range(i, j) if gE[k] >= s]

        st, inv, snps, reps, dels, ins = read_asmqc(a.bcftools, a.gvcf, chrom, sp, reg, kmax_w)
        chains = read_chains(a.chains, chrom, a.ref_prefix)
        # every inserted assembly bp (insertions and replacement inserts) within the widest window around genic space
        ins = []
        for p, r, al in query(a.bcftools, a.gvcf, chrom, reg, r"%POS\t%REF\t%ALT{0}\n", max(near_w), extra=["-i", "ILEN>0"]):
            ins.append((int(p), len(al) - (1 if al[0] == r else 0)))
        ins.sort()
        ins_pos = np.array([p for p, _ in ins], np.int64); ins_len = np.array([l for _, l in ins], np.int64)
        ins_cum = np.concatenate([[0], np.cumsum(ins_len)])

        def ins_near(s, e, own=0):
            out = {}
            for w in near_w:
                i = np.searchsorted(ins_pos, s - w, "left"); j = np.searchsorted(ins_pos, e + w, "right")
                out[f"near_inserted_bp_{w}"] = int(ins_cum[j] - ins_cum[i]) - own
            return out

        def feat(s, e):
            fb = {A_CDS: 0, A_UTR: 0, A_INTRON: 0, A_FLANK: 0}
            gb = 0
            for i0, i1 in sp.spans(s, e):
                c = np.bincount(ann[i0:i1], minlength=5)
                for k in fb: fb[k] += int(c[k])
                gb += i1 - i0
            return gb, fb

        def ctx(s, e):
            fi = 0.0
            for i0, i1 in sp.spans(s, e):
                fi += inv[i0:i1].sum()
            fi /= max(1, e - s + 1)
            cs = {c: cover_frac(v, s, e) for c, v in chains.items()}
            best = max(cs.items(), key=lambda x: (round(x[1], 6), x[0])) if cs else ("", 0)
            return round(fi, 3), (best[0] if best[1] >= 0.5 else "")

        snp_pos = np.array(snps, np.int64)

        def add(cls, s, e, **kw):
            nonlocal iid
            gb, fb = feat(s, e)
            if gb == 0:
                return None
            fi, cc = ctx(s, e)
            row = dict(chrom=chrom, start=s - 1, end=e, cls=cls, interval_id=f"i{iid}",
                       genes=",".join(genes_over(s, e)) or ".", genic_bp=gb, cds_bp=fb[A_CDS], utr_bp=fb[A_UTR],
                       intron_bp=fb[A_INTRON], flank_bp=fb[A_FLANK], inv_frac=fi, chain_context=cc or ".")
            row.update(kw); iid += 1
            iv_rows.append(row); counts[cls] = counts.get(cls, 0) + 1
            return row

        # replacements, with the quick forced-alignment estimate
        est_in = []
        for s, e, dseq, iseq in reps:
            ld, li = e - s + 1, len(iseq)
            ratio = min(ld, li) / max(ld, li)
            cls = "replacement_similar_length" if ratio >= a.similar_ratio else "replacement_other"
            row = add(cls, s, e, deleted_bp=ld, inserted_bp=li, length_ratio=round(ratio, 4), **ins_near(s, e, li))
            if row is not None and a.awscore and ld <= a.est_max_len and li <= a.est_max_len and li > 0:
                est_in.append((row, s, dseq.upper(), iseq.upper()))
        if est_in:
            pr = subprocess.run([a.awscore], input="".join(f"{k}\t{d}\t{i}\n" for k, (_, _, d, i) in enumerate(est_in)),
                                capture_output=True, text=True, check=True).stdout
            for l in pr.split("\n"):
                if not l:
                    continue
                f = l.split("\t")
                row, s, _, _ = est_in[int(f[0])]
                offs = np.array([int(x) for x in f[12].split(",")], np.int64) if f[12] != "." else np.zeros(0, np.int64)
                p = s + offs
                row.update(est_snps=int(f[7]), est_identity=float(f[5]), est_aligned_cols=int(f[6]),
                           est_ts=int(f[8]), est_tv=int(f[9]), est_gaps=int(f[10]), est_gap_bp=int(f[11]),
                           est_longest_run=longest_consecutive(p, 2), est_max_in_10bp=max_in_window(p, 10),
                           est_max_in_20bp=max_in_window(p, 20), est_max_in_100bp=max_in_window(p, 100),
                           est_penalty_aligned=int(f[3]), est_penalty_replacement=int(f[4]))
                for x in p.tolist():
                    pred_rows.append((chrom, x, row["interval_id"]))
        for s, e in dels:
            add("deletion", s, e, deleted_bp=e - s + 1, inserted_bp=0, **ins_near(s, e))
        # unaligned genic bases
        mm = runs_of(st == MISSING)
        for i0, i1 in split_runs_at_gaps(sp, mm):
            s, e = int(sp.pos(i0)), int(sp.pos(i1 - 1))
            add("unaligned", s, e, deleted_bp=0, inserted_bp=0)
        # inverted but aligned (INV-flagged reference/SNP bases)
        mm = runs_of(inv & ((st == REF) | (st == SNP)))
        for i0, i1 in split_runs_at_gaps(sp, mm):
            s, e = int(sp.pos(i0)), int(sp.pos(i1 - 1))
            add("inverted_aligned", s, e)
        # SNP clusters where asmqc aligned (union over settings)
        win = []
        for k, w in clusters:
            win += dense_windows(snp_pos, k, w)
        for s, e in merge(win):
            sel = snp_pos[(snp_pos >= s) & (snp_pos <= e)]
            kw = {f"max_in_{w}bp": max_in_window(sel, w) for w in sorted({w for _, w in clusters})}
            kw["settings_met"] = ",".join(f"{k}in{w}" for k, w in clusters if max_in_window(sel, w) >= k)
            add("snp_cluster", s, e, n_asmqc_snps=int(sel.size), longest_run=longest_consecutive(sel, 2), **kw)

        # per-window summary (B73 span of each interval, clipped to windows)
        crow = [r for r in iv_rows if r["chrom"] == chrom]
        clen_ = int(sp.E[-1]); W = a.window; nw = (clen_ + W - 1) // W
        wb = {c: np.zeros(nw, np.int64) for c in WCLS}; wn = {c: np.zeros(nw, np.int64) for c in WCLS}
        for r in crow:
            s0, e0 = r["start"], r["end"]
            wn[r["cls"]][min(nw - 1, s0 // W)] += 1
            for w in range(s0 // W, min(nw - 1, (e0 - 1) // W) + 1):
                wb[r["cls"]][w] += min(e0, (w + 1) * W) - max(s0, w * W)
        for w in range(nw):
            win_rows.append(dict(chrom=chrom, start=w * W, end=min(clen_, (w + 1) * W),
                                 **{f"{c}_bp": int(wb[c][w]) for c in WCLS}, **{f"{c}_n": int(wn[c][w]) for c in WCLS}))
        if not cg:
            print(f"[{time.time() - t0:.0f}s] {chrom}: {len(reps)} replacements, {len(dels)} deletions, {len(snps)} SNPs",
                  file=sys.stderr)
            continue
        # per-gene summary
        cls_mask = {}
        classes = ["replacement_similar_length", "replacement_other", "deletion", "unaligned", "inverted_aligned", "snp_cluster"]
        for c in classes:
            m = np.zeros(sp.n, bool)
            for r in crow:
                if r["cls"] == c:
                    sp.paint(m, r["start"] + 1, r["end"], True)
            cls_mask[c] = m
        by_gene = {}
        for r in crow:
            for g in r["genes"].split(","):
                by_gene.setdefault(g, []).append(r)
        for g in cg:
            d = genes[g]
            spans = [x for s, e in per_gene[g] for x in sp.spans(s, e)]
            L = sum(i1 - i0 for i0, i1 in spans)
            row = dict(gene_id=g, gene_name=d["name"], chrom=chrom, start=d["start"] - 1, end=d["end"], strand=d["strand"],
                       genic_bp=L)
            flagged = np.zeros(0, bool)
            tot_any = 0; tot_score = 0
            for c in classes:
                bp = sum(int(cls_mask[c][i0:i1].sum()) for i0, i1 in spans)
                row[f"{c}_bp"] = bp; row[f"{c}_frac"] = round(bp / max(1, L), 4)
            anym = np.zeros(L, bool); scm = np.zeros(L, bool); o = 0
            for i0, i1 in spans:
                n = i1 - i0
                for c in classes:
                    anym[o:o + n] |= cls_mask[c][i0:i1]
                    if c in score_classes:
                        scm[o:o + n] |= cls_mask[c][i0:i1]
                o += n
            rs = [r for r in by_gene.get(g, [])]
            row["flagged_bp"] = int(anym.sum()); row["flagged_frac"] = round(row["flagged_bp"] / max(1, L), 4)
            row["n_intervals"] = len(rs)
            row["largest_block_bp"] = max((r["end"] - r["start"] for r in rs), default=0)
            row["est_snps_in_flagged"] = sum(r.get("est_snps", 0) for r in rs if r["cls"].startswith("replacement")) + \
                sum(r.get("n_asmqc_snps", 0) for r in rs if r["cls"] == "snp_cluster")
            row["score"] = round(scm.sum() / max(1, L), 4)
            gene_rows.append(row)
        print(f"[{time.time() - t0:.0f}s] {chrom}: {len(reps)} replacements, {len(dels)} deletions, {len(snps)} SNPs in genic space",
              file=sys.stderr)

    cols = ["chrom", "start", "end", "cls", "interval_id", "genes", "genic_bp", "cds_bp", "utr_bp", "intron_bp", "flank_bp",
            "deleted_bp", "inserted_bp", "length_ratio"] + [f"near_inserted_bp_{w}" for w in near_w] + ["inv_frac", "chain_context",
            "n_asmqc_snps", "longest_run"] + [f"max_in_{w}bp" for w in sorted({w for _, w in clusters})] + ["settings_met",
            "est_snps", "est_identity", "est_aligned_cols", "est_longest_run", "est_max_in_10bp", "est_max_in_20bp",
            "est_max_in_100bp", "est_ts", "est_tv", "est_gaps", "est_gap_bp", "est_penalty_aligned", "est_penalty_replacement"]
    hdr = {"cls": "class"}
    with open(a.out_prefix + ".intervals.tsv", "w") as fo:
        fo.write("\t".join(hdr.get(c, c) for c in cols) + "\n")
        corder = {c: i for i, c in enumerate(chroms)}
        for r in sorted(iv_rows, key=lambda r: (corder[r["chrom"]], r["start"], r["end"])):
            fo.write("\t".join(str(r.get(c, ".")) for c in cols) + "\n")
    if gene_rows:
        gcols = list(gene_rows[0].keys())
        with open(a.out_prefix + ".genes.tsv", "w") as fo:
            fo.write("\t".join(gcols) + "\n")
            for r in sorted(gene_rows, key=lambda r: -r["score"]):
                fo.write("\t".join(str(r[c]) for c in gcols) + "\n")
    if win_rows:
        wcols = list(win_rows[0].keys())
        with open(a.out_prefix + ".windows.tsv", "w") as fo:
            fo.write("\t".join(wcols) + "\n")
            for r in win_rows:
                fo.write("\t".join(str(r[c]) for c in wcols) + "\n")
    with gzip.open(a.out_prefix + ".pred_snps.tsv.gz", "wt") as fo:
        fo.write("chrom\tpos\tinterval_id\n")
        for c, p, i in pred_rows:
            fo.write(f"{c}\t{p}\t{i}\n")
    summ = dict(gvcf=a.gvcf, genic=a.genic, whole_genome=bool(a.whole_genome or not a.gff), n_genes_loaded=len(genes), flank=a.flank, biotypes=a.biotypes, n_genes=len(gene_rows),
                genic_bp=int(sum(r["genic_bp"] for r in gene_rows)) if gene_rows else int(sum(e - s + 1 for v in regions.values() for s, e in v)), screened_bp=int(sum(e - s + 1 for v in regions.values() for s, e in v)), intervals=counts, n_pred_snps=len(pred_rows),
                clusters=a.clusters, similar_ratio=a.similar_ratio, score_classes=a.score_classes)
    if a.bed:
        summ["flagged_bed"] = write_flagged_bed(a, iv_rows, chroms)
    if a.peaks:
        summ["peaks"] = overlap_peaks(a.peaks, iv_rows, a.out_prefix + ".peaks.tsv")
    summ["seconds"] = round(time.time() - t0, 1)
    summ["max_rss_gb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)
    json.dump(summ, open(a.out_prefix + ".summary.json", "w"), indent=1)
    print(json.dumps(summ, indent=1), file=sys.stderr)


def resolve_chroms(spec, bcftools, gvcf):
    """--chroms: comma list, 'all' (gVCF ##contig lines), 'covered' (contigs with records) or @FILE."""
    if spec.startswith("@"):
        return [l.split()[0] for l in open(spec[1:]) if l.strip() and not l.startswith("#")]
    if spec in ("all", "covered"):
        hdr = subprocess.run([bcftools, "view", "-h", gvcf], capture_output=True, text=True, check=True).stdout
        names = re.findall(r"##contig=<ID=([^,>]+)", hdr)
        if spec == "covered":
            idx = subprocess.run([bcftools, "index", "-s", gvcf], capture_output=True, text=True, check=True).stdout
            have = {l.split("\t")[0] for l in idx.splitlines() if l}
            names = [c for c in names if c in have]
        return names
    return spec.split(",")


def gvcf_sample(bcftools, gvcf):
    try:
        out = subprocess.run([bcftools, "query", "-l", gvcf], capture_output=True, text=True, check=True).stdout.split()
        return out[0] if out else None
    except Exception:
        return None


def write_flagged_bed(a, iv_rows, chroms):
    """recommended flag set as BED6 + line, reference, genes, class_detail; '#' header makes the file self-identifying."""
    line = a.line_name or gvcf_sample(a.bcftools, a.gvcf) or re.sub(r"(\.g)?\.vcf(\.gz)?$", "", os.path.basename(a.gvcf))
    ref = a.ref_name or a.ref_prefix
    rows = []
    for r in iv_rows:
        c, ln = r["cls"], r["end"] - r["start"]
        if c == "snp_cluster" and a.bed_cluster in str(r.get("settings_met", "")).split(","):
            name = "snp_cluster"
        elif c == "deletion" and ln >= a.bed_min_indel:
            name = "deletion"
        elif c.startswith("replacement") and ln >= a.bed_min_indel:
            name = "replacement"
        else:
            continue
        rows.append((r["chrom"], r["start"], r["end"], name, r.get("genes", "."), c))
    order = {c: i for i, c in enumerate(chroms)}
    rows.sort(key=lambda x: (order.get(x[0], len(order)), x[0], x[1], x[2]))
    out = a.out_prefix + ".flagged.bed"
    n = {}
    with open(out, "w") as fo:
        fo.write(f"# line\t{line}\n# reference\t{ref}\n")
        fo.write(f"# flags\tsnp_cluster with {a.bed_cluster} (settings_met); deletion and replacement_* with reference "
                 f"length (end-start) >= {a.bed_min_indel} bp\n")
        fo.write(f"# source\t{os.path.abspath(a.gvcf)}\n")
        fo.write(f"# script\t{os.path.abspath(__file__)} {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        fo.write("#chrom\tstart\tend\tname\tscore\tstrand\tline\treference\tgenes\tclass_detail\n")
        for c, s, e, nm, g, cd in rows:
            fo.write(f"{c}\t{s}\t{e}\t{nm}\t0\t.\t{line}\t{ref}\t{g or '.'}\t{cd}\n")
            d = n.setdefault(nm, [0, 0]); d[0] += 1; d[1] += e - s
    return {k: {"n": v[0], "bp": v[1]} for k, v in n.items()}


def overlap_peaks(path, iv_rows, out):
    by = {}
    for r in iv_rows:
        by.setdefault(r["chrom"], []).append(r)
    for c in by:
        by[c].sort(key=lambda r: r["start"])
    n = hit = 0; per = {}
    with open(path) as fh, open(out, "w") as fo:
        fo.write("chrom\tstart\tend\tname\tflagged_classes\tinterval_ids\tgenes\tdistance_to_nearest_flag\n")
        for l in fh:
            if not l.strip() or l[0] == "#" or l.lower().startswith(("chrom", "track")):
                continue
            f = re.split(r"[\t ]+", l.rstrip("\n"))
            c, s, e = f[0], int(f[1]), int(f[2]); nm = f[3] if len(f) > 3 else "."
            rs = by.get(c, [])
            hits = [r for r in rs if r["start"] < e and r["end"] > s]
            dist = 0 if hits else min((max(r["start"] - e, s - r["end"]) for r in rs), default=-1)
            cl = sorted({r["cls"] for r in hits})
            fo.write(f"{c}\t{s}\t{e}\t{nm}\t{','.join(cl) or '.'}\t{','.join(r['interval_id'] for r in hits) or '.'}\t"
                     f"{','.join(sorted({g for r in hits for g in r['genes'].split(',')})) or '.'}\t{dist}\n")
            n += 1; hit += bool(hits)
            for x in cl:
                per[x] = per.get(x, 0) + 1
    return dict(n_peaks=n, in_any_flag=hit, by_class=per)


if __name__ == "__main__":
    main()
