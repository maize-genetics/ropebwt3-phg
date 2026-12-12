#!/usr/bin/env python3
"""Pilot gene list: --n random genes of the functional set (random.seed(--seed), file order) plus --add genes;
MSA subset: --msa random genes of the pilot (seed + 1), always including the --add genes.

    make_pilot.py --functional genes_functional.tsv --n 1000 --seed 1 --add chr17_gene_781 --msa 100 --out-dir OUT
"""
import argparse, random
ap = argparse.ArgumentParser()
ap.add_argument("--functional", required=True); ap.add_argument("--out-dir", required=True)
ap.add_argument("--n", type=int, default=1000); ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--add", default="chr17_gene_781"); ap.add_argument("--msa", type=int, default=100)
a = ap.parse_args()
rows = [l.rstrip("\n").split("\t") for l in open(a.functional)][1:]
names = [r[0] for r in rows]
random.seed(a.seed); pick = random.sample(names, a.n)
add = [g for g in a.add.split(",") if g]
for g in add:
    print(g, "in functional set" if g in names else "NOT in functional set (added anyway)")
    if g not in pick: pick.append(g)
with open(f"{a.out_dir}/pilot_genes.tsv", "w") as o:
    o.write("gene\n"); [o.write(g + "\n") for g in pick]
random.seed(a.seed + 1); msa = random.sample(pick[:a.n], a.msa - len(add)) + add
with open(f"{a.out_dir}/msa_genes.tsv", "w") as o:
    o.write("gene\n"); [o.write(g + "\n") for g in msa]
print(len(pick), "pilot genes;", len(msa), "MSA genes")
