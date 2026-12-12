#!/usr/bin/env python3
"""One scorecard row from a pilot run directory (metrics.txt, discordance.txt, cds_indels.txt, sites.tsv).

    scorecard.py --label NAME --dir PILOT_DIR [--timing r.timing.tsv] [--header]
Columns: self-check variants, rebuild failures, aligned share (24 full), haplotypes per gene, T007 per kb per gamete
(all | without clustered genes), T020 closest pair per kb, T020 two of three, clean Zea-shared piN/piS (full24),
in-frame share of CDS indels (all | shared by >= 2 plants), <INS> >= 10 kb rows, wall s (regsnp run at 16 threads).
"""
import argparse, gzip, os, pickle, re
ap = argparse.ArgumentParser()
ap.add_argument("--label", required=True); ap.add_argument("--dir", required=True); ap.add_argument("--timing", default="")
ap.add_argument("--header", action="store_true"); ap.add_argument("--genes", default="", help="gene list (default: the Tripsacum pilot list)")
ap.add_argument("--contig", default="", help="contig_metrics.py output file: adds the contiguity columns")
a = ap.parse_args(); D = a.dir
m = open(os.path.join(D, "metrics.txt")).read(); dc = open(os.path.join(D, "discordance.txt")).read()
ci = open(os.path.join(D, "cds_indels.txt")).read() if os.path.exists(os.path.join(D, "cds_indels.txt")) else ""
selfv = re.search(r"genes \d+; variants (\d+)", m).group(1)
reb = re.search(r"reconstructed exactly: \d+; failed: (\d+)", m).group(1)
al = re.search(r"mean aligned share over the 24 full assemblies: ([\d.]+)", m).group(1)
t7 = re.findall(r"T007 (\S+) vs nearer parent copy: .*?= ([\d.]+) per kb\n.*?without them ([\d.]+) per kb", dc, re.S)
t7s = " ".join(f"{float(x[1]):.3f}"[1:] + "/" + f"{float(x[2]):.3f}"[1:] for x in t7)
t20 = re.search(r"T020 closest pair: .*?= ([\d.]+) per kb", dc).group(1)
two = re.search(r"T020 two of three identical: \d+/\d+ = ([\d.]+)", dc).group(1)
z = m.split("clean models, zea_shared 1")[1] if "clean models, zea_shared 1" in m else ""
pnps = re.search(r"full24\t[\d.]+\t[\d.]+\t([\d.]+)", z).group(1) if z else "na"
inf = re.search(r"in-frame share: as called ([\d.]+)", ci); sh = re.search(r"only indels shared by >= 2 plants \(\d+ rows\): in frame ([\d.]+)", ci)
nins = sum(1 for l in open(os.path.join(D, "sites.tsv")) if "\tINS\t" in l and int(l.split("\t")[6]) >= 10000)
genes = [l.strip() for l in open(a.genes or "/local/workdir/esb33/tripsacum_grits/impute27/proto_snps/pilot_genes.tsv")][1:]
hp = 0
for g in genes:
    d = pickle.load(gzip.open(os.path.join(D, "genes", g + ".pkl.gz"))); hp += sum(1 for h in d["haps"].values() if h["intervals"])
wall = ""
if a.timing and os.path.exists(a.timing):
    x = open(a.timing).read().splitlines(); h = x[0].split("\t"); v = x[1].split("\t"); wall = v[h.index("run_wall_s")]
cols = ["label", "self", "rebuild_fail", "aligned24", "haps_per_gene", "T007_all/unclust(.xxx) C011 C023 C027 C050", "T020_pair", "T020_2of3",
        "piN/piS_zea", "inframe_all", "inframe_2plants", "INS>=10kb", "wall16_s"]
row = [a.label, selfv, reb, al, f"{hp / len(genes):.2f}", t7s, t20, two, pnps, inf.group(1) if inf else "na", sh.group(1) if sh else "na", str(nins), wall]
if a.contig and os.path.exists(a.contig):
    h, v = [l.rstrip("\n").split("\t") for l in open(a.contig)][:2]
    for k, x in zip(h, v):
        if k != "carrier_cells": cols.append(k); row.append(x)
if a.header: print("\t".join(cols))
print("\t".join(row))
