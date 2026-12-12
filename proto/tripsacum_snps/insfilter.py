#!/usr/bin/env python3
"""Filter large insertions: keep an <INS> >= --min-len only if both flanks are supported by an exact match of >= --k bp
(a run of '=' columns in the haplotype's alignment) within --dist bp of the insertion on each side; otherwise drop the
call and make its two flanking reference bases missing. Writes a filtered copy of the per-gene pickles.

    insfilter.py --in PILOT_DIR --genes pilot_genes.tsv --out PILOT_DIR_FILTERED
"""
import argparse, gzip, os, pickle, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import parse_cigar, subtract_positions
ap = argparse.ArgumentParser()
for x in ("in", "genes", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--min-len", type=int, default=10000); ap.add_argument("--k", type=int, default=21); ap.add_argument("--dist", type=int, default=500)
a = ap.parse_args()
genes = [l.strip() for l in open(a.genes)][1:]
os.makedirs(os.path.join(a.out, "genes"), exist_ok=True)
st = collections.Counter()
for g in genes:
    d = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz"))); R0 = d["R0"]
    for n, h in d["haps"].items():
        big = [v for v in h["variants"] if v[3] == "INS" and v[4] >= a.min_len]
        if not big: continue
        runs = []                                   # reference intervals (region coords) of '=' runs >= k
        for rs, hs, cig in h["blocks"]:
            r = rs
            for ln, op in parse_cigar(cig):
                if op in "=M" and ln >= a.k: runs.append((r, r + ln))
                if op in "=XMD": r += ln
        keep = []; drop = []
        for v in big:
            b = v[0] + 1 - R0                         # insertion boundary (region coords): between b-1 and b
            left = any(e > b - a.dist and s < b and min(e, b) - max(s, b - a.dist) >= a.k for s, e in runs)
            right = any(s < b + a.dist and e > b and min(e, b + a.dist) - max(s, b) >= a.k for s, e in runs)
            (keep if left and right else drop).append(v)
        st["kept"] += len(keep); st["dropped"] += len(drop)
        if drop:
            ds = set(id(v) for v in drop)
            h["variants"] = [v for v in h["variants"] if id(v) not in ds]
            h["intervals"] = subtract_positions(h["intervals"], [p for v in drop for p in (v[0], v[0] + 1)])
    with gzip.open(os.path.join(a.out, "genes", g + ".pkl.gz"), "wb", compresslevel=1) as o: pickle.dump(d, o)
print(dict(st))
