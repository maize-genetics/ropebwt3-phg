#!/usr/bin/env python3
"""Canonical calls in simple repeats: for every simple-repeat tract (homopolymer >= 5, di/tri >= 4 units) +/- --pad bp,
haplotypes whose local sequence is identical (window and its two edge bases inside one aligned interval; the reference
is never changed) get the same call set by construction (the most common call set among them;
ties broken by sort order). A haplotype is left alone when either window edge is not aligned by =/X or one of its calls
crosses the window edge. Writes a copy of the per-gene pickles.

    canon_repeats.py --in PILOT_DIR --genes genes.tsv --out PILOT_DIR_CANON
"""
import argparse, collections, gzip, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import repeat_mask, refmap, need, REF
ap = argparse.ArgumentParser()
for x in ("in", "genes", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--pad", type=int, default=10)
a = ap.parse_args()
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
os.makedirs(os.path.join(a.out, "genes"), exist_ok=True)
st = collections.Counter()
for g in genes:
    d = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz"))); R0, R = d["R0"], d["ref"]
    maps = {n: refmap(h["blocks"]) for n, h in d["haps"].items() if h["blocks"]}
    for s, e in repeat_mask(R):
        w0, w1 = s - a.pad, e + a.pad
        if w0 < 1 or w1 >= len(R): continue
        groups = collections.defaultdict(list)
        for n, h in d["haps"].items():
            m = maps.get(n)
            if n == REF or not m or (w0 - 1) not in m or w1 not in m: continue
            if not any(x <= R0 + w0 - 1 and R0 + w1 + 1 <= y for x, y in h["intervals"]): st["skipped_not_covered"] += 1; continue
            inside, cross = [], False
            for v in h["variants"]:
                lo, hi = need((v[0] - R0,) + tuple(v[1:]))
                if hi <= w0 or lo >= w1: continue
                if lo < w0 or hi > w1: cross = True; break
                inside.append(v)
            if cross: st["skipped_crossing"] += 1; continue
            loc = h["hapseq"][m[w0 - 1] + 1:m[w1]]
            groups[loc].append((n, tuple(sorted(inside))))
        for loc, mem in groups.items():
            sets = collections.Counter(vs for n, vs in mem)
            if len(sets) < 2: continue
            canon = sorted(sets.items(), key=lambda x: (-x[1], x[0]))[0][0]
            st["groups_changed"] += 1
            for n, vs in mem:
                if vs == canon: continue
                h = d["haps"][n]; drop = set(vs)
                h["variants"] = sorted([v for v in h["variants"] if v not in drop] + list(canon)); st["haplotype_windows_changed"] += 1
    with gzip.open(os.path.join(a.out, "genes", g + ".pkl.gz"), "wb", compresslevel=1) as o: pickle.dump(d, o)
print(dict(st))
