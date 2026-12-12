#!/usr/bin/env python3
"""Checks for the regsnp joint table with <DIV> rows (-J -D), using per-haplotype pickles (c2pickle.py) of the same run.

    div_checks.py --prefix REGSNP_PREFIX --pickles PILOT_DIR --regions regions.bed --out FILE

Site-level comparison (one event per site): rows are grouped by (position, type) for ordinary calls and by block cluster
for <DIV>; a haplotype's token at a site: missing if any row is -1, the row index where it is 1, 'ref' if all 0, 'other'
if only 2. Two haplotypes differ at a site when both have a token and the tokens differ. With <DIV>, ordinary rows inside
a <DIV> cluster span are skipped (the block allele is the one event there). Joint sequence of a pair = intersection of
their aligned intervals, plus, with <DIV>, the cluster spans where both are typed (not -1).
Reported without <DIV>, as a control with the ordinary rows inside <DIV> spans skipped but no block events
(spansSkipped, same joint sequence as DIV), and with <DIV>: aligned(-or-typed) share over the 24 full assemblies, haplotypes per gene, T007 each
gamete vs nearer parent copy per kb (all / without clustered genes: >= 5 events and > 1 per kb), T020 closest pair per kb
and two of three identical (genes with all pairs >= 1 kb joint). Also <DIV> rows and clusters per gene, and the <DIV>
rebuild check: each typed haplotype's sequence over the cluster span (from its pickle) equals the side-file allele.
"""
import argparse, collections, gzip, os, pickle, sys, bisect
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import refmap, REF, T066
ap = argparse.ArgumentParser()
for x in ("prefix", "pickles", "regions", "out"): ap.add_argument("--" + x, required=True)
a = ap.parse_args()
OUT = open(a.out, "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
names = [l.strip() for l in open(a.prefix + ".geno.names")]; NI = {n: i for i, n in enumerate(names)}
G = np.load(a.prefix + ".geno.npy")
regions = [l.rstrip("\n").split("\t") for l in open(a.regions)]
rows_by = collections.defaultdict(list)
with open(a.prefix + ".sites.tsv") as f:
    f.readline()
    for l in f:
        x = l.rstrip("\n").split("\t"); rows_by[x[8]].append((int(x[0]), int(x[2]) - 1, x[5], int(x[6]), x[7]))
dseq = collections.defaultdict(set)   # (region, span start, row hash) -> member sequences (row hash = group representative with -E)
if os.path.exists(a.prefix + ".div_alleles.tsv"):
    with open(a.prefix + ".div_alleles.tsv") as f:
        hd = f.readline().rstrip("\n").split("\t"); grouped = "group" in hd
        for l in f:
            x = l.rstrip("\n").split("\t")
            if grouped: dseq[(x[0], int(x[2]) - 1, x[7])].add(x[8])
            else: dseq[(x[0], int(x[2]) - 1, x[4])].add(x[7])
FULL = [n for n in names if n not in T066]
T20 = ("Td-C062-T020", "C070-T020", "C076-T020"); T7 = ("C011-T007", "C023-T007", "C027-T007", "C050-T007"); COP = ("T007p-copy1", "T007p-copy2")
def union(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]
def inter(A, B): return [(max(s, x), min(e, y)) for s, e in A for x, y in B if max(s, x) < min(e, y)]
def bp(iv): return sum(e - s for s, e in iv)
res = {m: collections.defaultdict(float) for m in ("noDIV", "spansSkipped", "DIV")}
t7 = {m: {gm: [] for gm in T7} for m in res}; t20 = {m: [] for m in res}
cov = {m: collections.Counter() for m in res}; tot_bp = 0; hpg = {m: [] for m in res}
divrows = []; divcl = []; reb = collections.Counter(); spanlen = []
for chrom, s0, e0, g in [r[:4] for r in regions]:
    d = pickle.load(gzip.open(os.path.join(a.pickles, "genes", g + ".pkl.gz"))); R0, R = d["R0"], d["ref"]
    rows = rows_by.get(g, [])
    div = [r for r in rows if r[2] == "DIV"]; ordn = [r for r in rows if r[2] != "DIV"]
    clusters = sorted({(r[1], r[1] + r[3]) for r in div})
    divrows.append(len(div)); divcl.append(len(clusters)); spanlen += [ce - cs for cs, ce in clusters]
    typed = {n: [] for n in names}
    for cs, ce in clusters:
        rr = [r for r in div if r[1] == cs and r[1] + r[3] == ce]
        for n in names:
            if G[rr[0][0], NI[n]] != -1: typed[n].append((cs, ce))
        # <DIV> rebuild: typed carriers' sequence over the span equals the side-file allele
        for r in rr:
            seq = dseq.get((g, cs, r[4].split(":")[0]), set())
            for n in names:
                if G[r[0], NI[n]] != 1: continue
                h = d["haps"][n]; m = refmap(h["blocks"]); x, y = cs - 1 - R0, ce - R0
                if x not in m or y not in m: reb["edge_outside_clipped_blocks"] += 1; continue
                reb["ok" if h["hapseq"][m[x] + 1:m[y]] in seq else "fail"] += 1
    tot_bp += (int(e0) - int(s0)) - R.count("N")
    span = {"noDIV": {n: union(d["haps"][n]["intervals"]) for n in names}}
    span["DIV"] = {n: union(list(d["haps"][n]["intervals"]) + typed[n]) for n in names}
    span["spansSkipped"] = span["DIV"]
    for m in res:
        for n in FULL: cov[m][n] += bp(span[m][n])
        hpg[m].append(sum(1 for n in names if span[m][n]))
    # site groups
    def groups(mode):
        gs = collections.defaultdict(list)
        for r in ordn:
            if mode in ("DIV", "spansSkipped") and any(cs <= r[1] < ce for cs, ce in clusters): continue
            gs[(r[1], r[2])].append(r)
        if mode == "DIV":
            for r in div: gs[("DIV", r[1], r[1] + r[3])].append(r)
        return gs
    for m in res:
        gs = groups(m)
        def token(n, grp):
            j = NI[n]; codes = [G[r[0], j] for r in grp]
            if -1 in codes: return None
            for r, c in zip(grp, codes):
                if c == 1: return r[0]
            return "ref" if all(c == 0 for c in codes) else "other"
        def compare(A, B):
            J = inter(span[m][A], span[m][B]); L = bp(J)
            if L < 1000: return None
            ev = 0
            for k, grp in gs.items():
                p = k[1] if k[0] == "DIV" else k[0]
                if not any(x <= p < y for x, y in J): continue
                ta, tb = token(A, grp), token(B, grp)
                if ta is not None and tb is not None and ta != tb: ev += 1
            return ev, L
        for gm in T7:
            rr = [x for x in (compare(gm, c) for c in COP) if x]
            if rr: t7[m][gm].append(min(rr, key=lambda x: x[0] / x[1]))
        rr = [compare(T20[i], T20[j]) for i in range(3) for j in range(i + 1, 3)]
        if all(rr): t20[m].append(rr)
P(f"run {a.prefix}; regions {len(regions)}")
P("method\taligned(-or-typed)24\thaps/gene\tT007 all/unclust C011 C023 C027 C050\tT020 closest pair/kb\tT020 2of3 (genes)")
for m in ("noDIV", "spansSkipped", "DIV"):
    s7 = []
    for gm in T7:
        ev = sum(x[0] for x in t7[m][gm]); L = sum(x[1] for x in t7[m][gm]); un = [x for x in t7[m][gm] if not (x[0] >= 5 and x[0] / (x[1] / 1000) > 1)]
        s7.append(f"{ev / (L / 1000):.3f}/{sum(x[0] for x in un) / (sum(x[1] for x in un) / 1000):.3f}")
    cp = [min(rr, key=lambda x: x[0] / x[1]) for rr in t20[m]]
    two = sum(1 for rr in t20[m] if any(x[0] == 0 for x in rr))
    P(f"{m}\t{np.mean([cov[m][n] / tot_bp for n in FULL]):.4f}\t{np.mean(hpg[m]):.2f}\t{' '.join(s7)}\t{sum(x[0] for x in cp) / (sum(x[1] for x in cp) / 1000):.4f}\t{two / max(1, len(t20[m])):.4f} ({len(t20[m])})")
P(f"<DIV> per region: rows mean {np.mean(divrows):.1f} (median {np.median(divrows):.0f}, max {max(divrows)}), block clusters mean {np.mean(divcl):.1f}; regions with any {sum(1 for x in divcl if x)}")
if spanlen: P(f"<DIV> block spans: {len(spanlen)}; length quantiles 10/50/90/99%: " + " ".join(str(int(np.percentile(spanlen, q))) for q in (10, 50, 90, 99)) + f"; max {max(spanlen)}; share >= 2 kb {np.mean(np.array(spanlen) >= 2000):.3f}")
P(f"<DIV> rebuild (carrier sequence over the span is one of its row's side-file sequences): {dict(reb)}")
ref_nonzero = sum(1 for g in rows_by for r in rows_by[g] if G[r[0], NI[REF]] not in (0,))
P(f"self check: rows where Florida a is not 0: {ref_nonzero}")
OUT.close()
