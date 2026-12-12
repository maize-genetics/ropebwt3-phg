#!/usr/bin/env python3
"""Describe genes whose located copy fails synteny in many haplotypes, and whether lift-guided locating recovers them.

    synfail.py --synteny cells_syn.tsv.synteny.tsv --min-fail 16 --lift panel.k50_s200.lift --lens panel.len.txt \
        --clusters clusters.tsv --modes cells_lift.tsv.modes.tsv --gff REF.gff --assemblies assemblies_fasta.tsv \
        --fai-dir FAI --runs pilot_syn pilot_lift --out synfail.tsv

Columns: failing haplotypes (T066p excluded), distance to the nearer chromosome end, lift anchor positions (distinct
reference positions with >= 1 carrier point) in the 50 kb left and right flanks and per 10 kb nearest the gene, N bases
in the reference +/- 50 kb, reference clusters of the gene (coverage >= 0.3; > 1 = gene k-mers elsewhere in the
reference within the chromosome, a tandem array or repeat), lift modes and haplotypes aligned in each run.
"""
import argparse, collections, gzip, os, pickle, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, read_gff, Fasta, read_assemblies
ap = argparse.ArgumentParser()
for x in ("synteny", "lift", "lens", "clusters", "modes", "gff", "assemblies", "fai-dir", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--min-fail", type=int, default=16); ap.add_argument("--runs", nargs="+", required=True); ap.add_argument("--win", type=int, default=50000)
a = ap.parse_args()
fails = collections.Counter()
for l in open(a.synteny).readlines()[1:]:
    x = l.split("\t")
    if x[2] == "0" and not x[1].startswith("T066p"): fails[x[0]] += 1
genes = sorted(g for g, n in fails.items() if n >= a.min_fail)
GFF = read_gff(a.gff, set(genes))
hdr = open(a.lift, "rb").read(21); n_seq, n_pt = np.frombuffer(hdr[5:21], np.int64)
off = np.fromfile(a.lift, np.int64, count=n_seq + 1, offset=21)
dt = np.dtype([("cpos", "<i8"), ("rpos", "<i8"), ("csid", "<i4"), ("rsid", "<i4")])
pt = np.memmap(a.lift, dt, "r", offset=21 + 8 * (n_seq + 1), shape=(n_pt,))
lens = [l.rstrip("\n").split("\t") for l in open(a.lens)]; names = [x[0] for x in lens]; sidx = {n: i for i, n in enumerate(names)}
rp = collections.defaultdict(list)          # reference chrom -> reference positions with any carrier point (same-named chromosomes)
chroms = sorted({GFF[g]["chrom"] for g in genes})
for i, n in enumerate(names):
    if n.startswith(REF): continue
    ch = n.rsplit("_", 1)[1]
    if ch not in chroms: continue
    s = np.asarray(pt[off[i]:off[i + 1]]); rs = sidx[f"{REF}_{ch}"]; rp[ch].append(np.unique(s["rpos"][s["rsid"] == rs]))
rp = {c: np.unique(np.concatenate(v)) for c, v in rp.items()}
CL = collections.defaultdict(list)
for l in open(a.clusters).readlines()[1:]:
    g, h, ctg, s, e, cv = l.rstrip("\n").split("\t")
    if h == REF and float(cv) >= 0.3: CL[g].append((int(s), int(e), float(cv)))
modes = collections.defaultdict(collections.Counter)
for l in open(a.modes).readlines()[1:]:
    x = l.split("\t"); modes[x[0]][x[2]] += 1
fa = Fasta(dict(read_assemblies(a.assemblies))[REF], REF, a.fai_dir)
with open(a.out, "w") as o:
    o.write("gene\tchrom\tstart\tend\tfail_haps\tdist_chrom_end\tlift_ref_pos_left\tlift_ref_pos_right\tnearest_left_kb\tnearest_right_kb\tref_N_100kb\tref_clusters\tref_cluster_spread_kb\tlift_modes\t" + "\t".join("aligned_" + r for r in a.runs) + "\n")
    for g in genes:
        d = GFF[g]; c = d["chrom"]; Rs, Re = d["start0"] - 1000, d["end"] + 1000; L = fa.length(f"{REF}_{c}")
        r = rp.get(c, np.zeros(0)); left = r[(r >= Rs - a.win) & (r < Rs)]; right = r[(r >= Re) & (r < Re + a.win)]
        nl = (Rs - left.max()) / 1000 if len(left) else float("nan"); nr = (right.min() - Re) / 1000 if len(right) else float("nan")
        nN = fa.fetch(f"{REF}_{c}", Rs - a.win, Re + a.win).count("N")
        cl = CL.get(g, []); spread = (max(x[1] for x in cl) - min(x[0] for x in cl)) / 1000 if cl else 0
        al = []
        for run in a.runs:
            dd = pickle.load(gzip.open(os.path.join(run, "genes", g + ".pkl.gz"))); al.append(sum(1 for h in dd["haps"].values() if h["intervals"]))
        o.write(f"{g}\t{c}\t{d['start0'] + 1}\t{d['end']}\t{fails[g]}\t{min(Rs, L - Re)}\t{len(left)}\t{len(right)}\t{nl:.1f}\t{nr:.1f}\t{nN}\t{len(cl)}\t{spread:.0f}\t"
                f"{','.join(f'{k}:{v}' for k, v in sorted(modes[g].items()))}\t" + "\t".join(map(str, al)) + "\n")
print(open(a.out).read())
