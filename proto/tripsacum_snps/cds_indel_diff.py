#!/usr/bin/env python3
"""CDS indels called by one run and not the other (inside both runs' aligned intervals), clean Zea-shared models.

    cds_indel_diff.py --a RUN_A --b RUN_B --models gene_models.tsv --gff REF.gff

Per haplotype call (small del/ins with its affected base in a CDS segment): sets shared / A only / B only, in-frame share
of each, and classes of the A-only calls (first choices): homopolymer (inserted/deleted bases one base, touching a run of
it >= 5), near an interval edge (within 10 bp of either end of the A interval holding it: mask, N or alignment edge),
near a large event (within 50 bp of a <DEL>/<INS> of the same haplotype), carried only by T066p gametes (all A carriers
at that position are T066p).
"""
import argparse, collections, gzip, os, pickle, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_gff, need
ap = argparse.ArgumentParser()
for x in ("a", "b", "models", "gff"): ap.add_argument("--" + x, required=True)
a = ap.parse_args()
keep = set()
for l in open(a.models).readlines()[1:]:
    x = l.rstrip("\n").split("\t")
    if x[8] == "1" and x[11] == "complete" and x[12] == "1": keep.add(x[0])
GFF = read_gff(a.gff, keep)
def inter(A, B): return [(max(s, x), min(e, y)) for s, e in A for x, y in B if max(s, x) < min(e, y)]
C = collections.Counter(); cls = collections.Counter()
for g in sorted(keep):
    A = pickle.load(gzip.open(os.path.join(a.a, "genes", g + ".pkl.gz"))); B = pickle.load(gzip.open(os.path.join(a.b, "genes", g + ".pkl.gz")))
    R0, R = A["R0"], A["ref"]; cds = GFF[g]["cds"]
    incds = lambda p: any(s <= p < e for s, e in cds)
    carriers = collections.defaultdict(set)
    for n, h in A["haps"].items():
        for v in h["variants"]:
            if v[3] in ("del", "ins"): carriers[(v[0], v[1], v[2])].add(n)
    for n in A["haps"]:
        ha, hb = A["haps"][n], B["haps"][n]
        J = inter(ha["intervals"], hb["intervals"])
        if not J: continue
        sel = lambda h: {(v[0], v[1], v[2], v[3], v[4]) for v in h["variants"] if v[3] in ("del", "ins") and incds(v[0] + 1) and any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)}
        sa, sb = sel(ha), sel(hb)
        for lab, st in (("shared", sa & sb), ("A_only", sa - sb), ("B_only", sb - sa)):
            for v in st:
                C[(lab, "n")] += 1; C[(lab, "inframe")] += v[4] % 3 == 0
        big = [v[0] for v in ha["variants"] if v[3] in ("DEL", "INS")]
        for v in sa - sb:
            fr = "inframe" if v[4] % 3 == 0 else "frameshift"
            seq = v[1][1:] if v[3] == "del" else v[2][1:]; p = v[0] - R0 + 1
            homo = len(set(seq)) == 1 and any(m.group()[0] == seq[0] and m.start() <= p + len(seq) and m.end() >= p for m in re.finditer(r"A{5,}|C{5,}|G{5,}|T{5,}", R[max(0, p - 30):p + 30]) for _ in [0]) if False else None
            # homopolymer test in reference coordinates
            homo = False
            if len(set(seq)) == 1:
                for m in re.finditer(r"A{5,}|C{5,}|G{5,}|T{5,}", R):
                    if m.group()[0] == seq[0] and m.start() <= p + 1 and m.end() >= p - 1: homo = True; break
            iv = next(((x, y) for x, y in ha["intervals"] if x <= v[0] < y), None)
            edge = iv is not None and (v[0] - iv[0] <= 10 or iv[1] - (v[0] + 1 + v[4]) <= 10)
            nearbig = any(abs(b - v[0]) <= 50 for b in big)
            t066 = carriers[(v[0], v[1], v[2])] and all(x.startswith("T066p") for x in carriers[(v[0], v[1], v[2])])
            for k, f in (("homopolymer", homo), ("near_interval_edge", edge), ("near_large_event", nearbig), ("T066p_only", t066)):
                cls[(k, fr)] += bool(f)
            cls[("any_of_these", fr)] += bool(homo or edge or nearbig or t066); cls[("total", fr)] += 1
print(f"A = {a.a}\nB = {a.b}\nclean Zea-shared genes {len(keep)}")
print("set\tcalls\tin frame")
for lab in ("shared", "A_only", "B_only"):
    n = C[(lab, "n")]; print(f"{lab}\t{n}\t{C[(lab, 'inframe')] / max(1, n):.3f}")
print("A-only classes (in frame / frameshift):")
for k in ("homopolymer", "near_interval_edge", "near_large_event", "T066p_only", "any_of_these", "total"):
    print(f"  {k}\t{cls[(k, 'inframe')]}\t{cls[(k, 'frameshift')]}")
