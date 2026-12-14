#!/usr/bin/env python
"""Genes x assemblies matrix from genic_prescreen.py outputs (<run-dir>/<line>.genes.tsv).

usage: gene_matrix.py --run-dir DIR --lines LINES.txt --out OUT.tsv [--column score]
Columns: gene_id, gene_name, chrom, start, end, n_lines_flagged (value > 0), then one column per line.
--column: any numeric column of genes.tsv (default 'score' = fraction of the gene in the --score-classes;
'flagged_frac' = fraction in any class)."""
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--run-dir", required=True); ap.add_argument("--lines", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--column", default="score")
ap.add_argument("--suffix", default="", help="file name suffix after the line name, e.g. '.vs-REF' for <line>.vs-REF.genes.tsv")
a = ap.parse_args()
lines = [l.strip() for l in open(a.lines) if l.strip()]
M = None
for L in lines:
    g = pd.read_csv(f"{a.run_dir}/{L}{a.suffix}.genes.tsv", sep="\t", usecols=["gene_id", "gene_name", "chrom", "start", "end", a.column])
    g = g.rename(columns={a.column: L}).set_index(["gene_id", "gene_name", "chrom", "start", "end"])
    M = g if M is None else M.join(g, how="outer")
M = M.fillna(0)
M.insert(0, "n_lines_flagged", (M > 0).sum(1))
M = M.reset_index().sort_values(["chrom", "start"], key=lambda s: s.map(lambda x: int(x[3:]) if isinstance(x, str) and x[3:].isdigit() else x) if s.name == "chrom" else s)
M.to_csv(a.out, sep="\t", index=False, float_format="%.4g")
