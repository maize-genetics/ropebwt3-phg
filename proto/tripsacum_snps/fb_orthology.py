#!/usr/bin/env python3
"""Orthology check of fallback-located cells (regsnp -f, status aligned_fb / partial_fb).

    fb_orthology.py --prefix REGSNP_PREFIX --regions regions.bed [--tol 500000]

For each fallback cell, the nearest previous and next regions (bed order, same chromosome) whose copy in the same
haplotype was located by the lift (status aligned / partial) predict where the copy should be: same contig, and a carrier
position within --tol (500 kb, first choice) of the position interpolated from the two neighbours (or extrapolated from
one, same orientation), in the order of the neighbours. Reports the share consistent and the SNP density (calls per kb
of aligned interval) of consistent and inconsistent cells, with lift-located cells as the reference.
"""
import argparse, collections
import numpy as np
ap = argparse.ArgumentParser()
for x in ("prefix", "regions"): ap.add_argument("--" + x, required=True)
ap.add_argument("--tol", type=int, default=500000)
a = ap.parse_args()
reg = [l.rstrip("\n").split("\t") for l in open(a.regions)]; ridx = {r[3]: i for i, r in enumerate(reg)}
cells = {}
f = open(a.prefix + ".cells.tsv"); h = f.readline().rstrip("\n").split("\t")
for l in f:
    x = dict(zip(h, l.rstrip("\n").split("\t"))); cells[(x["region"], x["assembly"])] = x
snp = collections.Counter(); alnbp = collections.Counter()
with open(a.prefix + ".calls.tsv") as f:
    f.readline()
    for l in f:
        x = l.split("\t", 7)
        if x[6] == "SNP": snp[(x[0], x[1])] += 1
with open(a.prefix + ".intervals.tsv") as f:
    f.readline()
    for l in f:
        x = l.rstrip("\n").split("\t"); alnbp[(x[0], x[1])] += int(x[4]) - int(x[3]) + 1
haps = sorted({k[1] for k in cells})
def lifted(c): return c and c["status"] in ("aligned", "partial")
res = collections.Counter(); dens = collections.defaultdict(list)
for (rn, hp), c in cells.items():
    if c["status"] in ("aligned", "partial") and alnbp[(rn, hp)] >= 1000: dens["lift"].append(snp[(rn, hp)] / alnbp[(rn, hp)] * 1000)
    if not c["status"].endswith("_fb"): continue
    i = ridx[rn]; chrom = reg[i][0]; mid = (int(reg[i][1]) + int(reg[i][2])) / 2
    nb = []
    for step in (-1, 1):
        j = i + step
        while 0 <= j < len(reg) and reg[j][0] == chrom:
            cj = cells.get((reg[j][3], hp))
            if lifted(cj): nb.append((reg[j], cj)); break
            j += step
    pos = (int(c["interval_start"]) + int(c["interval_end"])) / 2
    ok = False
    if nb:
        same = [x for x in nb if x[1]["contig"] == c["contig"]]
        if len(same) == len(nb):
            pts = [((int(r[1]) + int(r[2])) / 2, (int(x["interval_start"]) + int(x["interval_end"])) / 2, x["orientation"]) for r, x in same]
            if len(pts) == 2:
                (r1, c1, o1), (r2, c2, o2) = pts
                pred = c1 + (c2 - c1) * (mid - r1) / (r2 - r1) if r2 != r1 else c1
                between = min(c1, c2) - a.tol <= pos <= max(c1, c2) + a.tol
                ok = between and abs(pos - pred) <= a.tol
            else:
                (r1, c1, o1), = pts; sgn = 1 if o1 == "+" else -1
                ok = abs(pos - (c1 + sgn * (mid - r1))) <= a.tol
    k = "consistent" if ok else ("no_lifted_neighbour" if not nb else "inconsistent")
    res[k] += 1
    if alnbp[(rn, hp)] >= 1000: dens[k].append(snp[(rn, hp)] / alnbp[(rn, hp)] * 1000)
print(f"fallback cells: {sum(res.values())}: " + ", ".join(f"{k} {v} ({v / max(1, sum(res.values())):.3f})" for k, v in res.items()))
for k in ("lift", "consistent", "inconsistent", "no_lifted_neighbour"):
    v = dens.get(k, [])
    if v: print(f"SNPs per kb of aligned sequence, {k}: n {len(v)}, median {np.median(v):.2f}, mean {np.mean(v):.2f}, share > 30/kb {np.mean(np.array(v) > 30):.3f}")
