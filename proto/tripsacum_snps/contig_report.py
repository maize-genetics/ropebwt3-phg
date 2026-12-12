#!/usr/bin/env python3
"""Summary tables and two figures from contig_scan.py output (cells.tsv, breaks.tsv).

    contig_report.py --dir $O/r10_contig --models $O/genes_all/gene_models.tsv --figs FIGDIR

Carrier cell = gene x non-reference haplotype with >= 1 aligned base in the gene span. Full haplotypes = all but the three
T066p gametes. Length classes < 2 kb, 2-5, 5-10, > 10 kb (gene span). Gene classes from gene_models.tsv: complete and
zea_shared = 1 / complete and 0 / repaired.
"""
import argparse, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ap = argparse.ArgumentParser()
for x in ("dir", "models", "figs"): ap.add_argument("--" + x, required=True)
a = ap.parse_args()
OUT = open(os.path.join(a.dir, "contig_report.txt"), "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
def T(df): P(df.to_string()); P("")
C = pd.read_csv(os.path.join(a.dir, "cells.tsv"), sep="\t")
B = pd.read_csv(os.path.join(a.dir, "breaks.tsv"), sep="\t")
M = pd.read_csv(a.models, sep="\t")
M["gclass"] = np.where(M.orf_status == "repaired", "repaired", np.where(M.zea_shared == 1, "complete_zea_shared", "complete_not_shared"))
C = C.merge(M[["gene", "gclass"]], on="gene", how="left")
T066 = ("T066p-gC030", "T066p-gC031", "T066p-gC032")
C["set"] = np.where(C.hap.isin(T066), "T066p_gamete", "full")
C["lenclass"] = pd.cut(C.gene_len, [0, 2000, 5000, 10000, 1e12], right=False, labels=["<2kb", "2-5kb", "5-10kb", ">=10kb"])
P(f"cells with any block or interval in the unit: {len(C)}; with >= 1 aligned base in the gene span (carriers): {(C.aligned_bp > 0).sum()}")
P(f"cells with blocks but 0 aligned bases in the gene span: {(C.aligned_bp == 0).sum()}")
K = C[C.aligned_bp > 0].copy()
K["nint"] = K.n_intervals.clip(upper=5).map({1: "1", 2: "2", 3: "3", 4: "4", 5: "5+"})
K["dec"] = pd.cut(K.aligned_share, [0, .1, .2, .3, .4, .5, .6, .7, .8, .9, .99999, 1.0001], right=False,
                  labels=["0-10", "10-20", "20-30", "30-40", "40-50", "50-60", "60-70", "70-80", "80-90", "90-<100", "100"])
def summ(g):
    return pd.Series({"cells": len(g), "end_to_end": round(g.end_to_end.mean(), 4), "mean_intervals": round(g.n_intervals.mean(), 3),
                      "aligned_share_mean": round(g.aligned_share.mean(), 4), "longest_share_mean": round(g.longest_share.mean(), 4),
                      "cds_fully_aligned": round((g.cds_aligned_bp == g.cds_len).mean(), 4)})
P("== carrier cells, overall and by group ==")
rows = {"all": summ(K)}
for col in ("set", "lenclass", "gclass"):
    for k, g in K.groupby(col, observed=True): rows[f"{col}={k}"] = summ(g)
for k, g in K[K.set == "full"].groupby("lenclass", observed=True): rows[f"full,lenclass={k}"] = summ(g)
for k, g in K[K.set == "full"].groupby("gclass", observed=True): rows[f"full,gclass={k}"] = summ(g)
T(pd.DataFrame(rows).T)
P("== interval-count distribution (share of carrier cells) ==")
T(pd.concat({"all": K.nint.value_counts(normalize=True), **{k: g.nint.value_counts(normalize=True) for k, g in K.groupby("set")},
             **{f"full {k}": g.nint.value_counts(normalize=True) for k, g in K[K.set == "full"].groupby("lenclass", observed=True)},
             **{f"full {k}": g.nint.value_counts(normalize=True) for k, g in K[K.set == "full"].groupby("gclass")}}, axis=1).round(4).sort_index())
P("== aligned share of the gene span, decile bins (share of carrier cells; '100' = whole span) ==")
T(pd.concat({"all": K.dec.value_counts(normalize=True, sort=False), **{k: g.dec.value_counts(normalize=True, sort=False) for k, g in K.groupby("set")},
             **{f"full {k}": g.dec.value_counts(normalize=True, sort=False) for k, g in K[K.set == "full"].groupby("lenclass", observed=True)}}, axis=1).round(4))
P("aligned-share deciles (10..90%) of carrier cells, full haplotypes:", np.round(np.quantile(K[K.set == "full"].aligned_share, np.arange(.1, 1, .1)), 4).tolist())
P("longest-interval share deciles, full haplotypes:", np.round(np.quantile(K[K.set == "full"].longest_share, np.arange(.1, 1, .1)), 4).tolist())
P("\n== per haplotype ==")
T(K.groupby("hap").apply(summ).sort_values("end_to_end"))
# whole CDS aligned in all carriers
g = K.groupby("gene").apply(lambda x: (x.cds_aligned_bp == x.cds_len).all())
gf = K[K.set == "full"].groupby("gene").apply(lambda x: (x.cds_aligned_bp == x.cds_len).all())
ge = K.groupby("gene").end_to_end.all()
P(f"genes: {len(g)} with carriers; whole CDS aligned in all carriers: {g.mean():.4f} ({g.sum()}); in all full carriers: {gf.mean():.4f}; "
  f"gene span end to end in all carriers: {ge.mean():.4f}")
gc = M.set_index("gene").gclass
P("  by gene class (whole CDS in all carriers):", g.groupby(gc.reindex(g.index)).mean().round(4).to_dict())
# breaks
B["kind5"] = B.kind.map({"masked": "masked diverged", "short_drop": "short (<50 bp) in block", "unaligned_gap": "unaligned gap",
                         "N_gap_hap": "N / assembly gap", "N_hap": "N / assembly gap", "N_ref": "N / assembly gap",
                         "alignment_end": "alignment end", "contig_end": "alignment end"})
B["set"] = np.where(B.hap.isin(T066), "T066p_gamete", "full")
ngenes = K.gene.nunique(); ncells = len(K)
P(f"\n== breaks: {len(B)} in {ncells} carrier cells ({len(B) / ncells:.3f} per cell, {len(B) / ngenes:.2f} per gene over all its carriers) ==")
P("by kind (fine): count, share, median length, total bp"); T(B.groupby("kind").len.agg(["count", "median", "sum"]).assign(share=lambda d: (d["count"] / len(B)).round(4)))
P("by kind x location (count)"); T(pd.crosstab(B.kind, B.location, margins=True))
P("by kind x location (bp in the break)"); T(B.groupby("kind")[["cds_bp", "utr_bp", "intron_bp", "other_bp"]].sum())
P("breaks touching a gene end:", int(B.at_gene_end.sum()), "of", len(B))
P("break length deciles (10..90%) by kind:")
for k, x in B.groupby("kind"): P(f"  {k}: n={len(x)}", np.quantile(x.len, np.arange(.1, 1, .1)).astype(int).tolist())
P("  all:", np.quantile(B.len, np.arange(.1, 1, .1)).astype(int).tolist())
P("per gene (sum over its carrier cells), full haplotypes, mean breaks by location:",
  (B[B.set == "full"].groupby("location").size() / ngenes).round(3).to_dict())
P("per gene, mean breaks by kind:", (B.groupby("kind").size() / ngenes).round(3).to_dict())
OUT.close()

# figures
plt.rcParams.update({"font.size": 14, "axes.titlesize": 15, "axes.labelsize": 14, "xtick.labelsize": 14, "ytick.labelsize": 14, "legend.fontsize": 14})
F = K[K.set == "full"]; vc = F.nint.value_counts(normalize=True).reindex(["1", "2", "3", "4", "5+"]).fillna(0)
fig, ax = plt.subplots(figsize=(7, 5))
bars = ax.bar(vc.index, vc.values * 100, color="#2a78d6", width=0.7, edgecolor="#fcfcfb", linewidth=2)
for b_, v in zip(bars, vc.values): ax.text(b_.get_x() + b_.get_width() / 2, v * 100 + 1, f"{v * 100:.1f}%", ha="center", fontsize=14, color="#0b0b0b")
ax.set_xlabel("aligned intervals overlapping the gene span"); ax.set_ylabel("gene x haplotype cells (%)")
ax.set_title(f"Full haplotypes, {len(F):,} carrier cells", fontsize=15)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.set_ylim(0, max(vc.values) * 115); fig.tight_layout(); fig.savefig(os.path.join(a.figs, "contiguity_intervals.png"), dpi=150)
order = ["masked diverged", "short (<50 bp) in block", "unaligned gap", "N / assembly gap", "alignment end"]
cols = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
bins = np.logspace(0, np.log10(max(B.len.max(), 10) * 1.1), 50)
fig, ax = plt.subplots(figsize=(9, 5.5))
data = [B.len[B.kind5 == k].values for k in order]
ax.hist(data, bins=bins, stacked=True, color=cols, label=[f"{k} ({len(d):,})" for k, d in zip(order, data)], edgecolor="#fcfcfb", linewidth=0.5)
ax.set_xscale("log"); ax.set_xlabel("break length on the reference (bp, inside the gene span)"); ax.set_ylabel("breaks")
ax.set_title("Unaligned stretches inside gene spans (all 26 haplotypes)", fontsize=15); ax.legend(frameon=False)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(os.path.join(a.figs, "contiguity_breaks.png"), dpi=150)
