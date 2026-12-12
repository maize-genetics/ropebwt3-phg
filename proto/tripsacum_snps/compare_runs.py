#!/usr/bin/env python3
"""Compare two pilot runs (e.g. C regsnp vs Python pilot_lift): per-haplotype calls inside the intersection of both
runs' aligned intervals (shared / A only / B only, by SNP, small indel, large event) and genotype concordance at
shared joint-table sites (after merge.py of each run).

    compare_runs.py --a PILOT_C --b PILOT_LIFT --genes pilot_genes.tsv --out compare.txt
"""
import argparse, collections, gzip, os, pickle, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import allele_keys, need
ap = argparse.ArgumentParser()
for x in ("a", "b", "genes", "out"): ap.add_argument("--" + x, required=True)
a = ap.parse_args()
genes = [l.strip() for l in open(a.genes)][1:]
OUT = open(a.out, "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
def inter(A, B): return [(max(s, s2), min(e, e2)) for s, e in A for s2, e2 in B if max(s, s2) < min(e, e2)]
cls = lambda k: "SNP" if k[0] == "SNP" else "small_indel" if k[0] in ("del", "ins") else "large"
tot = collections.Counter(); per = collections.defaultdict(collections.Counter); joint = 0; cells = collections.Counter()
for g in genes:
    A = pickle.load(gzip.open(os.path.join(a.a, "genes", g + ".pkl.gz"))); B = pickle.load(gzip.open(os.path.join(a.b, "genes", g + ".pkl.gz")))
    for n in A["haps"]:
        ha, hb = A["haps"][n], B["haps"][n]
        ia, ib = bool(ha["intervals"]), bool(hb["intervals"]); cells[(ia, ib)] += 1
        J = inter(ha["intervals"], hb["intervals"]); L = sum(e - s for s, e in J)
        if not J: continue
        joint += L
        cl = lambda vs: [v for v in vs if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)]
        ka, kb = allele_keys([cl(ha["variants"]), cl(hb["variants"])])
        sa = {k for k, v in ka}; sb = {k for k, v in kb}
        for k in sa & sb: tot[(cls(k), "shared")] += 1; per[n][(cls(k), "shared")] += 1
        for k in sa - sb: tot[(cls(k), "A_only")] += 1; per[n][(cls(k), "A_only")] += 1
        for k in sb - sa: tot[(cls(k), "B_only")] += 1; per[n][(cls(k), "B_only")] += 1
P(f"A = {a.a}\nB = {a.b}")
P("cells located (A, B): " + ", ".join(f"{k}: {v}" for k, v in sorted(cells.items())))
P(f"jointly aligned bp (sum over cells): {joint}")
P("class\tshared\tA_only\tB_only\tshare_shared_of_A\tshare_shared_of_B")
for c in ("SNP", "small_indel", "large"):
    s, x, y = tot[(c, "shared")], tot[(c, "A_only")], tot[(c, "B_only")]
    P(f"{c}\t{s}\t{x}\t{y}\t{s / max(1, s + x):.4f}\t{s / max(1, s + y):.4f}")
P("per haplotype (SNP shared / A only / B only; small indel shared / A only / B only):")
for n in sorted(per):
    c = per[n]; P(f"  {n}\t{c[('SNP', 'shared')]}\t{c[('SNP', 'A_only')]}\t{c[('SNP', 'B_only')]}\t{c[('small_indel', 'shared')]}\t{c[('small_indel', 'A_only')]}\t{c[('small_indel', 'B_only')]}")
# genotype concordance at shared joint-table sites
def table(d):
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "sites.tsv"))][1:]
    G = np.load(os.path.join(d, "geno.npz"))["geno"]
    key = {}
    for r in rows:
        k = (r[1], r[2], r[3], r[4], r[5]) if r[5] in ("SNP", "del", "ins", "DEL") else (r[1], r[2], r[3], r[4], r[5], "INS")
        if r[5] == "DEL": k = k + (r[6],)
        key[k] = int(r[0])
    return key, G
ka, Ga = table(a.a); kb, Gb = table(a.b)
sh = [k for k in ka if k in kb]
c = collections.Counter()
for k in sh:
    x, y = Ga[ka[k]], Gb[kb[k]]; ok = (x != -1) & (y != -1)
    t = "SNP" if k[4] == "SNP" else "indel"
    c[(t, "cells")] += int(ok.sum()); c[(t, "conc")] += int((x[ok] == y[ok]).sum())
    c[(t, "alt_cells")] += int((ok & ((x == 1) | (y == 1))).sum()); c[(t, "alt_conc")] += int((ok & (x == 1) & (y == 1)).sum())
P(f"joint-table sites: A {len(ka)}, B {len(kb)}, shared {len(sh)}")
for t in ("SNP", "indel"):
    P(f"genotype concordance at shared {t} sites: {c[(t, 'conc')]}/{c[(t, 'cells')]} = {c[(t, 'conc')] / max(1, c[(t, 'cells')]):.4f}; "
      f"among cells where either run has the alt: {c[(t, 'alt_conc')]}/{c[(t, 'alt_cells')]} = {c[(t, 'alt_conc')] / max(1, c[(t, 'alt_cells')]):.4f}")
