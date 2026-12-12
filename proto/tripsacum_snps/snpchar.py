#!/usr/bin/env python3
"""Characterise SNP calls found by only one of two runs (inside both runs' aligned intervals): share with >= 5 other
SNPs of the same haplotype within +-50 bp (in that run), share within 10 bp of a large event or a replacement (an
insertion and a deletion at the same anchor) of that haplotype, region class; also the asmqc-style count of SNPs with
>= 10 other SNPs within +-50 bp per run.

    snpchar.py --a RUN_A --b RUN_B --genes pilot_genes.tsv --gff REF.gff
"""
import argparse, bisect, collections, gzip, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import allele_keys, need, read_gff
ap = argparse.ArgumentParser()
for x in ("a", "b", "genes", "gff"): ap.add_argument("--" + x, required=True)
a = ap.parse_args()
genes = [l.strip() for l in open(a.genes)][1:]; GFF = read_gff(a.gff, set(genes))
def inter(A, B): return [(max(s, s2), min(e, e2)) for s, e in A for s2, e2 in B if max(s, s2) < min(e, e2)]
def regclass(ann, p):
    for s, e in ann["cds"]:
        if s <= p < e: return "CDS"
    for k in ("utr5", "utr3"):
        for s, e in ann[k]:
            if s <= p < e: return "UTR"
    return "intron" if ann["start0"] <= p < ann["end"] else "flank"
C = {"A_only": collections.Counter(), "B_only": collections.Counter(), "shared": collections.Counter()}
dense10 = collections.Counter(); nsnp = collections.Counter()
for g in genes:
    A = pickle.load(gzip.open(os.path.join(a.a, "genes", g + ".pkl.gz"))); B = pickle.load(gzip.open(os.path.join(a.b, "genes", g + ".pkl.gz")))
    ann = GFF[g]
    for n in A["haps"]:
        ha, hb = A["haps"][n], B["haps"][n]
        for lab, hh in (("A", ha), ("B", hb)):     # dense SNP count over the run's own calls
            ps = sorted(v[0] for v in hh["variants"] if v[3] == "SNP"); nsnp[lab] += len(ps)
            for p in ps:
                if bisect.bisect_right(ps, p + 50) - bisect.bisect_left(ps, p - 50) - 1 >= 10: dense10[lab] += 1
        J = inter(ha["intervals"], hb["intervals"])
        if not J: continue
        def ctx(hh):
            ps = sorted(v[0] for v in hh["variants"] if v[3] == "SNP")
            big = [v[0] for v in hh["variants"] if v[3] in ("INS", "DEL")]
            anch = collections.Counter(v[0] for v in hh["variants"] if v[3] in ("ins", "del", "INS", "DEL"))
            rep = [p for p, k in anch.items() if k >= 2] + big
            return ps, sorted(rep)
        ca, cb = ctx(ha), ctx(hb)
        cl = lambda vs: [v for v in vs if v[3] == "SNP" and any(x <= v[0] < y for x, y in J)]
        sa = {v[0]: v for v in cl(ha["variants"])}; sb = {v[0]: v for v in cl(hb["variants"])}
        for lab, keys, (ps, rep) in (("A_only", sa.keys() - sb.keys(), ca), ("B_only", sb.keys() - sa.keys(), cb), ("shared", sa.keys() & sb.keys(), ca)):
            for p in keys:
                c = C[lab]; c["n"] += 1
                if bisect.bisect_right(ps, p + 50) - bisect.bisect_left(ps, p - 50) - 1 >= 5: c["dense5"] += 1
                i = bisect.bisect_left(rep, p - 10)
                if i < len(rep) and rep[i] <= p + 10: c["near_large_or_replacement"] += 1
                c[regclass(ann, p)] += 1
print(f"A = {a.a}\nB = {a.b}")
print("set\tSNPs\t>=5 SNPs within 50 bp\twithin 10 bp of large/replacement\tflank\tintron\tUTR\tCDS")
for lab in ("A_only", "B_only", "shared"):
    c = C[lab]; n = max(1, c["n"])
    print(f"{lab}\t{c['n']}\t{c['dense5'] / n:.3f}\t{c['near_large_or_replacement'] / n:.3f}\t{c['flank'] / n:.3f}\t{c['intron'] / n:.3f}\t{c['UTR'] / n:.3f}\t{c['CDS'] / n:.3f}")
for lab in ("A", "B"):
    print(f"run {lab}: SNP calls {nsnp[lab]}, with >= 10 other SNPs within +-50 bp {dense10[lab]} = {dense10[lab] / max(1, nsnp[lab]):.4f}")
