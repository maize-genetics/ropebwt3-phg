#!/usr/bin/env python3
"""Rebuild check on per-region pickles: reference + a haplotype's calls == its aligned sequence, per aligned interval.

    rebuild.py --in DIR --regions regions.bed (name in column 4)
"""
import argparse, gzip, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import refmap
ap = argparse.ArgumentParser(); ap.add_argument("--in", required=True); ap.add_argument("--regions", required=True)
a = ap.parse_args(); IN = a.__dict__["in"]
ok = bad = 0; ex = []
for l in open(a.regions):
    g = l.rstrip("\n").split("\t")[3]
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz"))); R0, R = d["R0"], d["ref"]
    for n, h in d["haps"].items():
        if not h["intervals"]: continue
        m = refmap(h["blocks"]); vs = sorted(h["variants"], key=lambda v: (v[0], {"SNP": 0, "ins": 1, "INS": 1}.get(v[3], 2)))
        for s, e in h["intervals"]:
            s0, e0 = s - R0, e - R0
            if s0 not in m or (e0 - 1) not in m: continue
            out = []; p = s0; fail = False
            for v in vs:
                q = v[0] - R0
                if not (s0 <= q < e0): continue
                if q < p - 1 or (q < p and v[3] == "SNP"): fail = True; break
                if v[3] == "SNP": out.append(R[p:q]); out.append(v[2]); p = q + 1
                else:
                    out.append(R[p:q + 1]); p = max(p, q + 1)
                    if v[3] in ("del", "DEL"): p = q + 1 + v[4]
                    else: out.append(v[6] if v[3] == "INS" else v[2][1:])
            if not fail:
                out.append(R[p:e0]); fail = "".join(out) != h["hapseq"][m[s0]:m[e0 - 1] + 1]
            if fail: bad += 1; ex.append((g, n, s, e))
            else: ok += 1
print(f"intervals reconstructed exactly: {ok}; failed: {bad}; first failures {ex[:5]}")
