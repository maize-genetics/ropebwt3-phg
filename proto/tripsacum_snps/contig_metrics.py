#!/usr/bin/env python3
"""First-level contiguity metrics from contig_scan.py output (cells.tsv, breaks.tsv).

    contig_metrics.py --dir CONTIG_DIR [--exclude NAME,NAME] [--out FILE]

Carrier cell = gene x non-reference haplotype with >= 1 aligned base in the gene span (contig_scan.py). Haplotypes in
--exclude (default the three Tripsacum T066p gametes) are left out of the "full" set. Writes one tab-separated line
(header + values) and prints it:
  carrier_cells, end_to_end (share aligned from gene start to end in one interval), cds_whole (share with every CDS base
  aligned), genes_whole_all_carriers (share of genes where every carrier cell is end to end), masked_mb_cds / _utr /
  _intron (diverged-block masked bp inside gene spans, summed over haplotypes, from breaks of kind 'masked').
"""
import argparse, collections, csv, os
ap = argparse.ArgumentParser()
ap.add_argument("--dir", required=True); ap.add_argument("--out", default="")
ap.add_argument("--exclude", default="T066p-gC030,T066p-gC031,T066p-gC032")
a = ap.parse_args()
ex = set(x for x in a.exclude.split(",") if x)
n = e2e = cdsw = 0; per_gene = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(a.dir, "cells.tsv")), delimiter="\t"):
    if r["hap"] in ex or int(r["aligned_bp"]) == 0: continue
    n += 1; e = r["end_to_end"] == "1"; e2e += e; cdsw += r["cds_aligned_bp"] == r["cds_len"]; per_gene[r["gene"]].append(e)
mb = collections.Counter()
for r in csv.DictReader(open(os.path.join(a.dir, "breaks.tsv")), delimiter="\t"):
    if r["hap"] in ex or r["kind"] != "masked": continue
    for k in ("cds", "utr", "intron"): mb[k] += int(r[k + "_bp"])
whole = sum(1 for v in per_gene.values() if all(v))
row = dict(carrier_cells=n, end_to_end=f"{e2e / max(1, n):.4f}", cds_whole=f"{cdsw / max(1, n):.4f}",
           genes_whole_all_carriers=f"{whole / max(1, len(per_gene)):.4f}",
           masked_mb_cds=f"{mb['cds'] / 1e6:.3f}", masked_mb_utr=f"{mb['utr'] / 1e6:.3f}", masked_mb_intron=f"{mb['intron'] / 1e6:.3f}")
txt = "\t".join(row) + "\n" + "\t".join(str(v) for v in row.values()) + "\n"
print(txt, end="")
if a.out: open(a.out, "w").write(txt)
