#!/usr/bin/env python3
"""Lift-guided locating of each gene's copy per haplotype (the lift chooses; k-mer clusters only refine).

    liftlocate.py --lift panel.k50_s200.lift --lens panel.len.txt --clusters clusters.tsv --fallback cells_syn.tsv \
        --cells rb_presence_cells.tsv --genes pilot_genes.tsv --gff REF.gff --out cells_lift.tsv

Per gene x haplotype (cut-offs first choices):
 anchors: lift points of the haplotype's same-named chromosome (contig HAP_chrN) whose reference position is on the
   gene's chromosome within --flank (50 kb) of the region (gene +/- 1 kb). For each orientation (+: carrier position
   increases with reference position, -: decreases) a DP chain (look-back 50; steps need dr > 0, d(o*c) > 0,
   d(o*c) <= 3 dr + 30 kb; score +1 per anchor minus min(1, |d(o*c) - dr| / 20 kb)); the longer chain sets the
   orientation and discards stray anchors.
 run: >= --min-run (3) chain anchors left of the region and >= 3 right of it. Predicted carrier interval = between the
   nearest chain anchor left of the region and the nearest right of it (+ the 50-mer).
 (a) a k-mer cluster of the gene (clusters.tsv, coverage >= 0.05) on that contig lies inside the interval (+/- 1 kb):
     take the best one inside;
 (b) none: the interval itself is the window when its length <= 3 x region length + 20 kb (alignment then decides;
     a failed alignment is missing); longer -> missing (b_too_long);
 (c) no run on one side: the previous rule (tie rule + synteny filter, --fallback table), flagged.
 The reference haplotype (no lift points) uses its own region (mode ref).
Writes the cells table (rb_presence_cells format; mode in OUT.modes.tsv).
"""
import argparse, collections, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, read_gff
ap = argparse.ArgumentParser()
for x in ("lift", "lens", "clusters", "fallback", "cells", "genes", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--flank", type=int, default=50000); ap.add_argument("--region-flank", type=int, default=1000)
ap.add_argument("--min-run", type=int, default=3); ap.add_argument("--tol", type=int, default=1000)
a = ap.parse_args()
hdr = open(a.lift, "rb").read(21); n_seq, n_pt = np.frombuffer(hdr[5:21], np.int64)
off = np.fromfile(a.lift, np.int64, count=n_seq + 1, offset=21)
dt = np.dtype([("cpos", "<i8"), ("rpos", "<i8"), ("csid", "<i4"), ("rsid", "<i4")])
pt = np.memmap(a.lift, dt, "r", offset=21 + 8 * (n_seq + 1), shape=(n_pt,))
names = [l.split("\t")[0] for l in open(a.lens)]; sidx = {n: i for i, n in enumerate(names)}
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
GFF = read_gff(a.gff, set(genes))
CACHE = {}
def anchors(hap, chrom):
    k = (hap, chrom)
    if k not in CACHE:
        cs = sidx.get(f"{hap}_{chrom}"); rs = sidx[f"{REF}_{chrom}"]
        if cs is None: CACHE[k] = (np.zeros(0, np.int64), np.zeros(0, np.int64))
        else:
            s = np.asarray(pt[off[cs]:off[cs + 1]]); s = s[s["rsid"] == rs]; o = np.argsort(s["rpos"], kind="stable")
            CACHE[k] = (s["rpos"][o].copy(), s["cpos"][o].copy())
        if len(CACHE) > 60: CACHE.pop(next(iter(CACHE)))
    return CACHE[k]

def chain(r, c):
    best = None
    for o in (1, -1):
        cc = o * c; n = len(r); f = [1.0] * n; p = [-1] * n
        for i in range(n):
            for j in range(max(0, i - 50), i):
                dr = r[i] - r[j]; dc = cc[i] - cc[j]
                if dr <= 0 or dc <= 0 or dc > 3 * dr + 30000: continue
                s = f[j] + 1 - min(1.0, abs(dc - dr) / 20000)
                if s > f[i]: f[i] = s; p[i] = j
        if n == 0: continue
        i = int(np.argmax(f)); idx = []
        while i >= 0: idx.append(i); i = p[i]
        idx = idx[::-1]
        if best is None or len(idx) > len(best[1]): best = (o, idx)
    return best

CLU = collections.defaultdict(list)
f = open(a.clusters); f.readline()
for l in f:
    g, h, ctg, s, e, cv = l.rstrip("\n").split("\t"); CLU[(g, h)].append((ctg, int(s), int(e), float(cv)))
FB = {}
f = open(a.fallback); f.readline()
for l in f:
    x = l.rstrip("\n").split("\t"); FB[(x[0], x[1])] = x
ORIG = {}
with open(a.cells) as f:
    header = f.readline()
    for l in f:
        x = l.rstrip("\n").split("\t")
        if x[0] in GFF: ORIG[(x[0], x[1])] = x
haps = sorted({k[1] for k in ORIG})
st = collections.Counter()
with open(a.out, "w") as o, open(a.out + ".modes.tsv", "w") as om:
    o.write(header); om.write("gene\tassembly\tmode\torientation\tleft_run\tright_run\tinterval_start\tinterval_end\n")
    for g in genes:
        d = GFF[g]; chrom = d["chrom"]; R0 = d["start0"] - a.region_flank; R1 = d["end"] + a.region_flank; RL = R1 - R0
        for h in haps:
            x = list(ORIG[(g, h)]); mode = ""; ori = "."; nl = nr = 0; I0 = I1 = ""
            if h == REF:
                x[8], x[9], x[10] = f"{REF}_{chrom}", str(R0 + a.region_flank - 150), str(R1 - a.region_flank + 150); mode = "ref"
            else:
                r, c = anchors(h, chrom)
                i0, i1 = np.searchsorted(r, R0 - a.flank), np.searchsorted(r, R1 + a.flank)
                rr, cc = r[i0:i1], c[i0:i1]; ch = chain(rr, cc) if len(rr) else None
                if ch:
                    on, idx = ch; cr = rr[idx]; ccs = cc[idx]
                    left = np.where(cr < R0)[0]; right = np.where(cr >= R1)[0]; nl, nr = len(left), len(right); ori = "+" if on == 1 else "-"
                if ch and nl >= a.min_run and nr >= a.min_run:
                    cl_, cr_ = ccs[left[-1]], ccs[right[0]]
                    I0, I1 = (int(cl_), int(cr_) + 50) if on == 1 else (int(cr_), int(cl_) + 50)
                    ctg = f"{h}_{chrom}"
                    inside = [k for k in CLU.get((g, h), []) if k[0] == ctg and k[1] >= I0 - a.tol and k[2] <= I1 + a.tol]
                    if I1 <= I0: mode = "b_bad_interval"; x[8] = x[9] = x[10] = ""
                    elif inside:
                        b = max(inside, key=lambda k: k[3]); x[8], x[9], x[10], x[2] = b[0], str(b[1]), str(b[2]), f"{b[3]:.4f}"; mode = "a"
                    elif I1 - I0 <= 3 * RL + 20000: x[8], x[9], x[10] = ctg, str(I0), str(I1); mode = "b"
                    else: mode = "b_too_long"; x[8] = x[9] = x[10] = ""
                else:
                    x = list(FB[(g, h)]); mode = "c"
            st[mode] += 1
            o.write("\t".join(x) + "\n"); om.write(f"{g}\t{h}\t{mode}\t{ori}\t{nl}\t{nr}\t{I0}\t{I1}\n")
print(dict(st))
