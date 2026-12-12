#!/usr/bin/env python3
"""Large-insertion consistency: haplotypes carrying nearly the same inserted sequence in one reference window, but as
different calls (another position, or split into pieces).

    ins_consistency.py --in PILOT_DIR --genes pilot_genes.tsv [--min-len 2000] [--win 2000]

Per gene and haplotype, <INS> calls >= --min-len are grouped into windows (chained when within --win bp of reference);
per window: the set of (position, length) calls and the concatenated inserted sequence. Two haplotypes' windows that
overlap are "the same insertion" when total inserted lengths agree within 10% and the 21-mer Jaccard index of the
inserted sequences is >= 0.8 (first choices); "inconsistent" when their call positions differ (other position or another number of pieces; lengths within 10%
become one joint-table row anyway).
"""
import argparse, collections, gzip, os, pickle, sys
ap = argparse.ArgumentParser()
for x in ("in", "genes"): ap.add_argument("--" + x, required=True)
ap.add_argument("--min-len", type=int, default=2000); ap.add_argument("--win", type=int, default=2000)
a = ap.parse_args(); IN = a.__dict__["in"]
genes = [l.strip() for l in open(a.genes)][1:]
def kset(s, k=21): return {s[i:i + k] for i in range(0, max(0, len(s) - k + 1), 3)}
st = collections.Counter(); ex = []
for g in genes:
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz")))
    W = {}
    for n, h in d["haps"].items():
        ins = sorted(v for v in h["variants"] if v[3] == "INS" and v[4] >= a.min_len and v[6])
        grp = []
        for v in ins:
            if grp and v[0] - grp[-1][-1][0] <= a.win: grp[-1].append(v)
            else: grp.append([v])
        W[n] = [(gr[0][0], gr[-1][0], tuple((v[0], v[4]) for v in gr), "".join(v[6] for v in gr)) for gr in grp]
    names = sorted(W)
    seen = set()
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            for w1 in W[names[i]]:
                for w2 in W[names[j]]:
                    if w1[1] + a.win < w2[0] or w2[1] + a.win < w1[0]: continue
                    L1, L2 = len(w1[3]), len(w2[3])
                    if abs(L1 - L2) > 0.1 * max(L1, L2): continue
                    k1, k2 = kset(w1[3]), kset(w2[3])
                    jac = len(k1 & k2) / max(1, len(k1 | k2))
                    if jac < 0.8: continue
                    st["same_insertion_pairs"] += 1
                    if tuple(x[0] for x in w1[2]) != tuple(x[0] for x in w2[2]):   # (lengths within 10% merge into one row anyway)
                        kind = "split_differently" if len(w1[2]) != len(w2[2]) else "different_position"
                        st[kind] += 1
                        key = (g, min(w1[0], w2[0]) // a.win)
                        if key not in seen: seen.add(key); st["windows_inconsistent"] += 1
                        if len(ex) < 6: ex.append((g, names[i], w1[2], names[j], w2[2], round(jac, 2)))
    st["genes"] += 1
print(f"run {IN}")
print(dict(st))
for e in ex: print("  example:", e)
