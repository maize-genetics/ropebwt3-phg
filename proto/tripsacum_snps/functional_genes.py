#!/usr/bin/env python3
"""Functional gene set for the SNP prototype: genes core or near_core "in place" by the RopeBWT k-mer measure with the
RopeBWT missing-segment mask (row ropebwt / rb_mask / in_place / all of rb_summary.tsv).

    functional_genes.py --cells rb_presence_cells.tsv --assemblies genes_assemblies.tsv --genes genes_ref.fa \
        --expect 33776 --out genes_functional.tsv

Logic copied from tripsacum-freezing-expression/scripts/pangenome_rb_compare.py (class table part):
in place = cov_in_place >= 0.5; full assemblies = share_of_gene_bases_covered >= 0.80 in genes_assemblies.tsv (24 assemblies, all but the three
T066p gametes; 0.90 gives 21 assemblies and 34,149 genes, not the 33,776 of rb_summary.tsv);
missing segment = run of >= 20 consecutive reference genes (chromosome order, genes with informative k-mers) not in
place in one assembly, masked; class from the number of full, unmasked assemblies with / without the gene.
Asserts the core + near_core count equals --expect.
"""
import argparse, collections, numpy as np
ap = argparse.ArgumentParser()
for x in ("cells", "assemblies", "genes", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--threshold", type=float, default=0.5); ap.add_argument("--full", type=float, default=0.80)
ap.add_argument("--run", type=int, default=20); ap.add_argument("--expect", type=int, default=33776)
a = ap.parse_args(); T = a.threshold
G = []
for l in open(a.genes):
    if l[0] == ">": g, c, s, e = l[1:].strip().split("|"); G.append((c, int(s), int(e), g))
G.sort(key=lambda x: (int(x[0][3:]) if x[0][3:].isdigit() else 99, x[1])); gi = {x[3]: i for i, x in enumerate(G)}
order = []; cov = {}
f = open(a.assemblies); h = f.readline().rstrip("\n").split("\t")
for l in f: x = l.rstrip("\n").split("\t"); order.append(x[0]); cov[x[0]] = float(x[h.index("share_of_gene_bases_covered")])
ai = {n: i for i, n in enumerate(order)}; nA = len(order); nG = len(G)
full = np.array([cov[n] >= a.full for n in order])
CI = np.full((nG, nA), np.nan); CA = np.full((nG, nA), np.nan)
f = open(a.cells); f.readline()
for l in f:
    x = l.rstrip("\n").split("\t"); i, j = gi[x[0]], ai[x[1]]; CI[i, j] = float(x[2]); CA[i, j] = float(x[3])
ok = ~np.isnan(CI).any(1)
RB = np.where(CI >= T, 2, np.where(CA >= T, 1, 0)).astype(np.int8)
chrom = np.array([x[0] for x in G])
def segmask(X, rows):
    mask = np.zeros((nG, nA), bool); idxs = np.where(rows)[0]
    for j in range(nA):
        for c in np.unique(chrom[idxs]):
            idx = idxs[chrom[idxs] == c]; v = X[idx, j] != 2; k = 0
            while k < len(v):
                if v[k]:
                    e = k
                    while e < len(v) and v[e]: e += 1
                    if e - k >= a.run: mask[idx[k:e], j] = True
                    k = e
                else: k += 1
    return mask
def classes(n_have, n_data):
    miss = n_data - n_have
    return np.where(n_data < 5, "few_data", np.where(miss == 0, "core", np.where(miss <= 2, "near_core", np.where(n_have == 1, "private", np.where(n_have <= 3, "rare", "shell")))))
mask = segmask(RB, ok); data = ~mask[:, full]; have = (RB[:, full] == 2) & data
cls = classes(have.sum(1), data.sum(1))
c = collections.Counter(cls[ok]); print("full assemblies:", int(full.sum()), [n for n, f in zip(order, full) if f])
print("classes (genes with informative k-mers):", dict(c))
sel = ok & np.isin(cls, ["core", "near_core"])
print("functional (core + near_core in place):", int(sel.sum()))
assert sel.sum() == a.expect, f"functional count {sel.sum()} != expected {a.expect}"
with open(a.out, "w") as o:
    o.write("gene\tchrom\tstart\tend\tclass\tn_full_with_data\tn_full_in_place\n")
    for i in np.where(sel)[0]:
        o.write(f"{G[i][3]}\t{G[i][0]}\t{G[i][1]}\t{G[i][2]}\t{cls[i]}\t{data[i].sum()}\t{have[i].sum()}\n")
