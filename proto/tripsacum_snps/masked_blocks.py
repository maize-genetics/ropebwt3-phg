#!/usr/bin/env python3
"""What are the masked (diverged) blocks? Tests on a regsnp run converted to pickles.

    masked_blocks.py --in PILOT_DIR --genes pilot_genes.tsv --out PILOT_DIR/masked_blocks.txt

Masked block (first choices): a run of >= 50 reference bases inside a haplotype's alignment blocks but outside its
aligned intervals (diverged-block mask; N and dropped-call spans are shorter). The haplotype sequence of a block is the
haplotype between the bases aligned (=/X) to the nearest aligned reference positions outside it.
Test 1, sister haplotypes: T020 gamete pairs, and each T007 gamete with its nearer parent copy (fewer differing calls per
gene). For a block masked in either member, both members' sequences over the union span are compared when the 200 bp on
each side is aligned in both and carries identical calls ("flanks identical"). Background: random 500-bp windows inside
both members' intervals, same pairs, identical-sequence share.
Test 2, all haplotypes: blocks of the 27 haplotypes clustered by overlap per gene; per cluster, haplotype sequences over
the union span (haplotypes masked or not, edges aligned); distinct sequences; flank groups = haplotypes with identical
calls in the 1 kb on each side; P(same flank group | same block sequence) vs P(same flank group | different sequence).
"""
import argparse, collections, gzip, os, pickle, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import refmap, need, parse_cigar
ap = argparse.ArgumentParser()
for x in ("in", "genes", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--min-len", type=int, default=50); ap.add_argument("--flank", type=int, default=200)
a = ap.parse_args(); IN = a.__dict__["in"]; random.seed(1)
genes = [l.strip() for l in open(a.genes)][1:]
OUT = open(a.out, "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
T20 = ("Td-C062-T020", "C070-T020", "C076-T020"); T7 = ("C011-T007", "C023-T007", "C027-T007", "C050-T007"); COP = ("T007p-copy1", "T007p-copy2")
def block_cov(h, R0):
    cov = []
    for rs, hs, cig in h["blocks"]:
        r = rs; st = None
        for n, op in parse_cigar(cig):
            if op in "=XMD": r += n
        cov.append((rs + R0, r + R0))
    return cov
def subtract(A, B):
    out = []
    for s, e in A:
        cur = s
        for x, y in sorted(B):
            if y <= cur or x >= e: continue
            if x > cur: out.append((cur, x))
            cur = max(cur, y)
        if cur < e: out.append((cur, e))
    return out
def inside(ivs, s, e): return any(x <= s and e <= y for x, y in ivs)
def seq_over(h, m, R0, s, e):
    """Haplotype sequence over reference [s, e) (chrom), between aligned (=/X) bases at s-1 and e; None if not aligned."""
    x, y = s - 1 - R0, e - R0
    if x not in m or y not in m: return None
    return h["hapseq"][m[x] + 1:m[y]]
def calls_in(h, s, e): return tuple(sorted((v[0], v[1], v[2]) for v in h["variants"] if s <= need(v)[0] and need(v)[1] <= e))
def disc(hA, hB):
    J = [(max(s, x), min(e, y)) for s, e in hA["intervals"] for x, y in hB["intervals"] if max(s, x) < min(e, y)]
    L = sum(y - x for x, y in J)
    if L < 1000: return None
    A = set(v[:3] for v in hA["variants"] if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)); B = set(v[:3] for v in hB["variants"] if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J))
    return len(A ^ B) / L
bins = lambda L: "50-199" if L < 200 else "200-499" if L < 500 else "500-1999" if L < 2000 else ">=2000"
T1 = collections.Counter(); BG = collections.Counter(); T2 = collections.Counter(); NS = collections.Counter()
for g in genes:
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz"))); R0 = d["R0"]; H = d["haps"]
    maps = {n: refmap(h["blocks"]) for n, h in H.items() if h["blocks"]}
    masked = {n: [(s, e) for s, e in subtract(block_cov(h, R0), h["intervals"]) if e - s >= a.min_len] for n, h in H.items() if h["blocks"]}
    pairs = [(T20[i], T20[j]) for i in range(3) for j in range(i + 1, 3)]
    for gm in T7:
        best = None
        for c in COP:
            if gm in maps and c in maps:
                r = disc(H[gm], H[c])
                if r is not None and (best is None or r < best[0]): best = (r, c)
        if best: pairs.append((gm, best[1]))
    for A, B in pairs:
        if A not in maps or B not in maps: continue
        blocks = sorted(set(masked.get(A, []) + masked.get(B, [])))
        # union spans of overlapping blocks
        merged = []
        for s, e in blocks:
            if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
            else: merged.append([s, e])
        for s, e in merged:
            fl, fr = (s - a.flank, s), (e, e + a.flank)
            if not all(inside(H[X]["intervals"], *f) for X in (A, B) for f in (fl, fr)): T1[("flank_not_aligned", bins(e - s))] += 1; continue
            if calls_in(H[A], *fl) != calls_in(H[B], *fl) or calls_in(H[A], *fr) != calls_in(H[B], *fr): T1[("flank_differs", bins(e - s))] += 1; continue
            sa = seq_over(H[A], maps[A], R0, s, e); sb = seq_over(H[B], maps[B], R0, s, e)
            if sa is None or sb is None: T1[("edge_not_aligned", bins(e - s))] += 1; continue
            both = any(x < e and s < y for x, y in masked.get(A, [])) and any(x < e and s < y for x, y in masked.get(B, []))
            k = "both_masked" if both else "one_masked"
            T1[(k, bins(e - s), "n")] += 1; T1[(k, bins(e - s), "identical")] += sa == sb
        # background: random 500-bp windows in both members' intervals
        J = [(max(s, x), min(e, y)) for s, e in H[A]["intervals"] for x, y in H[B]["intervals"] if min(e, y) - max(s, x) >= 502]
        for _ in range(3):
            if not J: break
            s, e = random.choice(J); p = random.randint(s + 1, e - 501)
            sa = seq_over(H[A], maps[A], R0, p, p + 500); sb = seq_over(H[B], maps[B], R0, p, p + 500)
            if sa is not None and sb is not None: BG["n"] += 1; BG["identical"] += sa == sb
    # test 2: clusters of blocks across all haplotypes
    allb = sorted((s, e) for n in masked for s, e in masked[n])
    clus = []
    for s, e in allb:
        if clus and s <= clus[-1][1]: clus[-1][1] = max(clus[-1][1], e)
        else: clus.append([s, e])
    for s, e in clus:
        seqs = {}; fl = {}
        for n, h in H.items():
            if n not in maps: continue
            q = seq_over(h, maps[n], R0, s, e)
            if q is None: continue
            seqs[n] = q
            if inside(h["intervals"], s - 1000, s) and inside(h["intervals"], e, e + 1000): fl[n] = (calls_in(h, s - 1000, s), calls_in(h, e, e + 1000))
        if len(seqs) < 2: continue
        nd = len(set(seqs.values())); NS[(bins(e - s), "clusters")] += 1; NS[(bins(e - s), "haps")] += len(seqs); NS[(bins(e - s), "distinct")] += nd
        ns = sorted(n for n in seqs if n in fl)
        for i in range(len(ns)):
            for j in range(i + 1, len(ns)):
                same_seq = seqs[ns[i]] == seqs[ns[j]]; same_fl = fl[ns[i]] == fl[ns[j]]
                T2[("same_seq" if same_seq else "diff_seq", "pairs")] += 1; T2[("same_seq" if same_seq else "diff_seq", "same_flank")] += same_fl
P(f"run {IN}")
P("\n== test 1: sister haplotypes over masked blocks (flanks of 200 bp aligned and with identical calls in both) ==")
P("block length\tboth masked: n / identical\tone masked: n / identical\tflank differs\tflank or edge not aligned")
for b in ("50-199", "200-499", "500-1999", ">=2000"):
    bn, bi = T1[("both_masked", b, "n")], T1[("both_masked", b, "identical")]; on, oi = T1[("one_masked", b, "n")], T1[("one_masked", b, "identical")]
    P(f"{b}\t{bn} / {bi / max(1, bn):.3f}\t{on} / {oi / max(1, on):.3f}\t{T1[('flank_differs', b)]}\t{T1[('flank_not_aligned', b)] + T1[('edge_not_aligned', b)]}")
P(f"background: random 500-bp aligned windows of the same pairs identical: {BG['identical']}/{BG['n']} = {BG['identical'] / max(1, BG['n']):.3f}")
P("\n== test 2: masked-block clusters across all haplotypes ==")
P("block length\tclusters\tmean haplotypes with sequence\tmean distinct sequences")
for b in ("50-199", "200-499", "500-1999", ">=2000"):
    c = NS[(b, "clusters")]
    if c: P(f"{b}\t{c}\t{NS[(b, 'haps')] / c:.1f}\t{NS[(b, 'distinct')] / c:.1f}")
ss, ds = T2[("same_seq", "pairs")], T2[("diff_seq", "pairs")]
P(f"haplotype pairs with the same block sequence: {ss}, share with identical 1-kb flanking calls {T2[('same_seq', 'same_flank')] / max(1, ss):.3f}; "
  f"pairs with different block sequence: {ds}, share with identical flanks {T2[('diff_seq', 'same_flank')] / max(1, ds):.3f}")
OUT.close()
