#!/usr/bin/env python3
"""Where do the T007 / T020 discordances come from? Classes, clustering per gene, region classes.

    discordance.py --in PILOT_DIR --genes pilot_genes.tsv --gff REF.gff --out PILOT_DIR/discordance.txt

Pairs: each T007 gamete vs its nearer parent copy (per gene, fewer discordant calls per kb); T020 closest pair of the
three gametes. Discordant call = allele present in one haplotype and not the other within their joint aligned
intervals (genes with >= 1 kb joint). Classes (first choices):
 a homopolymer length change: small indel whose inserted/deleted bases are all one base, touching a reference run of
   that base >= 5 bp; b other simple-repeat indel: small indel touching a simple repeat (homopolymer >= 5 or di/tri
   >= 4 units); c SNP inside or adjacent (1 bp) to a simple repeat; d SNP elsewhere; e small indel elsewhere;
 f large (>= 50 bp) event.
Clustered gene (pair): >= 5 discordant calls and > 1 per kb of joint sequence (wrong copy or recombinant) versus
isolated differences (base errors). Region classes on the reference position of the call: CDS, UTR, intron, flank.
"""
import argparse, bisect, collections, gzip, os, pickle, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_gff, repeat_mask, allele_keys, need, span
ap = argparse.ArgumentParser()
for x in ("in", "genes", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--min-joint", type=int, default=1000); ap.add_argument("--clu-n", type=int, default=5); ap.add_argument("--clu-kb", type=float, default=1.0)
a = ap.parse_args()
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
GFF = read_gff(a.gff, set(genes))
OUT = open(a.out, "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")

def inter(A, B):
    return [(max(s, s2), min(e, e2)) for s, e in A for s2, e2 in B if max(s, s2) < min(e, e2)]

class Gene:
    def __init__(s, g):
        d = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz")))
        s.d = d; R0, R = d["R0"], d["ref"]; s.R0 = R0; s.R = R; ann = GFF[g]; L = len(R)
        s.rep = [(x + R0, y + R0) for x, y in repeat_mask(R)]; s.rs = [x for x, y in s.rep]
        s.homo = [(m.start() + R0, m.end() + R0, m.group()[0]) for m in re.finditer(r"A{5,}|C{5,}|G{5,}|T{5,}", R)]
        s.hs = [x for x, y, b in s.homo]
        cls = ["flank"] * L
        for q in range(max(0, ann["start0"] - R0), min(L, ann["end"] - R0)): cls[q] = "intron"
        for k in ("utr5", "utr3"):
            for x, y in ann[k]:
                for q in range(max(0, x - R0), min(L, y - R0)): cls[q] = "UTR"
        for x, y in ann["cds"]:
            for q in range(max(0, x - R0), min(L, y - R0)): cls[q] = "CDS"
        s.cls = cls
    def touch(s, lst, starts, lo, hi):
        i = bisect.bisect_right(starts, hi) - 1
        while i >= 0:
            if lst[i][1] >= lo: return lst[i]
            if lst[i][1] < lo - 10000: break
            i -= 1
        return None
    def vclass(s, v):
        lo, hi = need(v)
        if v[3] in ("DEL", "INS"): return "f_large"
        if v[3] == "SNP":
            return "c_snp_repeat" if s.touch(s.rep, s.rs, lo - 1, hi + 1) else "d_snp_other"
        seq = v[1][1:] if v[3] == "del" else v[2][1:]
        h = s.touch(s.homo, s.hs, lo, hi)
        if h and len(set(seq)) == 1 and seq[0] == h[2]: return "a_homopolymer"
        return "b_repeat_indel" if s.touch(s.rep, s.rs, lo, hi) else "e_indel_other"
    def region(s, v):
        k, x, y = span(v); q = min(max(0, x - s.R0), len(s.R) - 1); return s.cls[q]
    def region_bp(s, J):
        c = collections.Counter()
        for x, y in J:
            for q in range(x - s.R0, y - s.R0): c[s.cls[q]] += 1
        return c
    def compare(s, A, B):
        hA, hB = s.d["haps"][A], s.d["haps"][B]
        J = inter(hA["intervals"], hB["intervals"]); L = sum(y - x for x, y in J)
        if L < a.min_joint: return None
        cl = lambda vs: [v for v in vs if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)]
        ka, kb = allele_keys([cl(hA["variants"]), cl(hB["variants"])])
        da = {k: v for k, v in ka}; db = {k: v for k, v in kb}
        disc = [da[k] for k in da.keys() - db.keys()] + [db[k] for k in db.keys() - da.keys()]
        return dict(J=J, L=L, disc=disc)

CL = ["a_homopolymer", "b_repeat_indel", "c_snp_repeat", "d_snp_other", "e_indel_other", "f_large"]
def report(name, pairs):
    """pairs: list of (Gene, result) chosen per gene."""
    tot = collections.Counter(); L = 0; Lc = 0; totc = collections.Counter(); ngc = 0
    reg = collections.Counter(); regbp = collections.Counter()
    for G, r in pairs:
        n = len(r["disc"]); clustered = n >= a.clu_n and n / (r["L"] / 1000) > a.clu_kb
        c = collections.Counter(G.vclass(v) for v in r["disc"]); L += r["L"]; tot.update(c)
        if clustered: ngc += 1
        else:
            Lc += r["L"]; totc.update(c)
            for v in r["disc"]: reg[G.region(v)] += 1
            regbp.update(G.region_bp(r["J"]))
    s = sum(tot.values()); sc = sum(totc.values())
    P(f"\n{name}: genes {len(pairs)}, joint {L / 1000:.0f} kb, discordant calls {s} = {s / (L / 1000):.4f} per kb")
    P("  class\tall_per_kb\tshare\tunclustered_per_kb")
    for k in CL: P(f"  {k}\t{tot[k] / (L / 1000):.4f}\t{tot[k] / max(1, s):.3f}\t{totc[k] / max(1, Lc / 1000):.4f}")
    P(f"  clustered genes (>= {a.clu_n} calls and > {a.clu_kb}/kb): {ngc}, holding {s - sc} of {s} calls ({(s - sc) / max(1, s):.3f}); "
      f"without them {sc / max(1, Lc / 1000):.4f} per kb; without them and without homopolymer length changes {(sc - totc['a_homopolymer']) / max(1, Lc / 1000):.4f} per kb")
    P("  unclustered genes, per kb of each region: " + ", ".join(f"{k} {reg[k] / max(1, regbp[k] / 1000):.4f} ({reg[k]} calls / {regbp[k] / 1000:.0f} kb)" for k in ("CDS", "UTR", "intron", "flank")))

T007 = ("C011-T007", "C023-T007", "C027-T007", "C050-T007"); COP = ("T007p-copy1", "T007p-copy2"); T020 = ("Td-C062-T020", "C070-T020", "C076-T020")
res = {g: [] for g in T007}; t20 = []; two_of_three = [0, 0, 0]   # n genes, identical, identical ignoring homopolymer
for g in genes:
    G = Gene(g)
    for gm in T007:
        rs = [x for x in (G.compare(gm, c) for c in COP) if x]
        if rs: res[gm].append((G, min(rs, key=lambda r: len(r["disc"]) / r["L"])))
    rr = []
    for i in range(3):
        for j in range(i + 1, 3):
            r = G.compare(T020[i], T020[j])
            if r: rr.append(r)
    if len(rr) == 3:
        two_of_three[0] += 1
        two_of_three[1] += any(len(r["disc"]) == 0 for r in rr)
        two_of_three[2] += any(all(G.vclass(v) == "a_homopolymer" for v in r["disc"]) for r in rr)
        t20.append((G, min(rr, key=lambda r: len(r["disc"]) / r["L"])))
for gm in T007: report(f"T007 {gm} vs nearer parent copy", res[gm])
report("T020 closest pair", t20)
n, i1, i2 = two_of_three
P(f"\nT020 two of three identical: {i1}/{n} = {i1 / max(1, n):.4f}; ignoring homopolymer length differences {i2}/{n} = {i2 / max(1, n):.4f}")
OUT.close()
