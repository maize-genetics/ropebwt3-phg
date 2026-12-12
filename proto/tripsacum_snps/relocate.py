#!/usr/bin/env python3
"""Re-pick each gene's in-place copy per haplotype with a collinearity tie rule; writes a cells table in the
rb_presence_cells.tsv format for the selected genes.

    relocate.py --hits 'hits_*.mem.gz' --gene-list genes_all.tsv --genomes genomes.tsv --cells rb_presence_cells.tsv \
        --genes pilot_genes.tsv --out cells_relocated.tsv

Clusters are rebuilt from the ropebwt3 mem hits exactly as in pangenome_rb_score.py (informative k-mer: occ <= 200
and all positions printed; positions on the haplotype's contig for the gene's chromosome; single linkage with gap
W = 3 x gene length + 20 kb; coverage = informative gene bases covered by the cluster's k-mers / informative bases).
Old rule: the first cluster with the highest coverage. New rule: clusters with coverage >= --near (0.90, first choice)
x the best are candidates; among them the one nearest the expected position wins. Expected position = midpoint
between the located copies (cells table, cov_in_place >= 0.5, same contig) of the nearest previous and next genes in
reference order (up to 5 genes away each side), or the one available; no neighbours -> old rule.
Prints how often the old-rule reconstruction matches the cells table (sanity check) and how many cells change.
"""
import argparse, glob, gzip, collections, sys
ap = argparse.ArgumentParser()
for x in ("hits", "gene-list", "genomes", "cells", "genes", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--near", type=float, default=0.90); ap.add_argument("--k", type=int, default=31)
ap.add_argument("--max-occ", type=int, default=200); ap.add_argument("--max-steps", type=int, default=5)
ap.add_argument("--clusters-out", default="", help="write every cluster with coverage >= 0.05 (gene, assembly, contig, start, end, coverage)")
a = ap.parse_args(); K = a.k
gids = [l.split("\t")[0] for l in open(a.genomes) if l.strip()]; nH = len(gids)
glist = {}
f = open(a.gene_list); f.readline()
for l in f:
    i, g, c, s, e, ln, nk = l.rstrip("\n").split("\t"); glist[int(i)] = (g, c, int(s), int(ln))
pilot = set(l.split("\t")[0].strip() for l in open(a.genes)) - {"gene"}
# reference gene order and located copies of all genes
order = sorted(glist.values(), key=lambda x: (int(x[1][3:]) if x[1][3:].isdigit() else 99, x[2]))
pos_in_order = {x[0]: i for i, x in enumerate(order)}
cells = {}; header = None
with open(a.cells) as f:
    header = f.readline()
    for l in f:
        x = l.rstrip("\n").split("\t")
        cells[(x[0], x[1])] = x
def located(g, h, chrom):
    x = cells.get((g, h))
    if not x or not x[8] or float(x[2]) < 0.5 or x[8].rsplit("_", 1)[1] != chrom: return None
    return int(x[9]), int(x[10])
def expected(g, h, chrom):
    i = pos_in_order[g]; prev = nxt = None
    for st in range(1, a.max_steps + 1):
        if prev is None and i - st >= 0 and order[i - st][1] == chrom: prev = located(order[i - st][0], h, chrom)
        if nxt is None and i + st < len(order) and order[i + st][1] == chrom: nxt = located(order[i + st][0], h, chrom)
    if prev and nxt: return (prev[1] + nxt[0]) / 2
    if prev: return prev[1]
    if nxt: return nxt[0]
    return None

def finish(gi, rec, out, stats):
    g, chrom, gs, ln = glist[gi]; W = ln * 3 + 20000
    inf = [False] * ln
    for o in rec["inf"]:
        for q in range(o, min(ln, o + K)): inf[q] = True
    ninf = sum(inf)
    for h in range(nH):
        hits = sorted(rec["inp"][h]); clusters = []; k0 = 0
        while k0 < len(hits):
            k1 = k0 + 1
            while k1 < len(hits) and hits[k1][0] - hits[k1 - 1][0] <= W: k1 += 1
            cv = bytearray(ln)
            for p, o, _ in hits[k0:k1]: cv[o:o + K] = b"\x01" * len(cv[o:o + K])
            clusters.append((sum(cv), hits[k0][2], hits[k0][0], hits[k1 - 1][0] + K)); k0 = k1
        if CL is not None:
            for c in clusters:
                if ninf and c[0] / ninf >= 0.05: CL.write(f"{g}\t{gids[h]}\t{c[1]}\t{c[2]}\t{c[3]}\t{c[0] / ninf:.4f}\n")
        old = None
        for c in clusters:
            if old is None or c[0] > old[0]: old = c
        new = old
        if clusters and old[0] > 0:
            cand = [c for c in clusters if c[0] >= a.near * old[0]]
            ex = expected(g, gids[h], chrom)
            if len(cand) > 1 and ex is not None:
                new = min(cand, key=lambda c: abs((c[2] + c[3]) / 2 - ex)); stats["near_ties_with_neighbours"] += 1
            elif len(cand) > 1: stats["near_ties_no_neighbours"] += 1
        x = cells.get((g, gids[h]))
        if x is not None and old is not None:
            stats["old_rule_matches_cells"] += (x[8] == old[1] and int(x[9]) == old[2] and int(x[10]) == old[3])
        stats["cells"] += 1
        if new is not None and old is not None and new is not old: stats["changed"] += 1; stats.setdefault("changed_list", []).append((g, gids[h], old[1:], new[1:]))
        if x is None: continue
        y = list(x)
        if new is not None:
            y[2] = f"{new[0] / ninf:.4f}" if ninf else "nan"; y[8], y[9], y[10] = new[1], str(new[2]), str(new[3])
        out.write("\t".join(y) + "\n")

stats = collections.Counter(); out = open(a.out, "w"); out.write(header)
CL = open(a.clusters_out, "w") if a.clusters_out else None
if CL: CL.write("gene\tassembly\tcontig\tstart\tend\tcoverage\n")
for fn in sorted(glob.glob(a.hits)):
    cur = None; rec = None
    for l in gzip.open(fn, "rt"):
        x = l.rstrip("\n").split("\t"); gi, o = map(int, x[0].split("_"))
        if gi != cur:
            if cur is not None: finish(cur, rec, out, stats)
            cur = gi; rec = {"inf": [], "inp": [[] for _ in range(nH)]}
        if int(x[1]) != 0 or int(x[2]) != K: continue
        occ = int(x[3])
        if occ > a.max_occ or int(x[4]) < occ: continue
        rec["inf"].append(o); chrom = glist[gi][1]
        for t in x[5:]:
            c, s, p = t.rsplit(":", 2); gname, ch = c.rsplit("_", 1)
            if ch == chrom: rec["inp"][gids.index(gname)].append((int(p), o, c))
    if cur is not None: finish(cur, rec, out, stats)
out.close()
if CL: CL.close()
ch = stats.pop("changed_list", [])
print(dict(stats))
for c in ch[:40]: print("  changed", c)
with open(a.out + ".changed.tsv", "w") as o:
    o.write("gene\tassembly\told\tnew\n")
    for g, h, old, new in ch: o.write(f"{g}\t{h}\t{old}\t{new}\n")
