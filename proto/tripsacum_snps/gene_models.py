#!/usr/bin/env python3
"""Check GFF parsing and gene models: translate each pilot gene's reference CDS (first mRNA), flag clean models
(CDS length multiple of 3, starts ATG, ends with a stop, no internal stop), add zea_shared from sharing_genes.tsv.

    gene_models.py --in PILOT_DIR --genes pilot_genes.tsv --gff REF.gff --sharing sharing_genes.tsv --out models.tsv
"""
import argparse, gzip, os, pickle, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_gff, cds_seq, model_check
ap = argparse.ArgumentParser()
for x in ("in", "genes", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--sharing", default="", help="table with gene and zea_shared columns (optional; NA without it)")
ap.add_argument("--show", default="chr17_gene_781"); ap.add_argument("--n-random", type=int, default=8)
a = ap.parse_args()
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
GFF = read_gff(a.gff, set(genes))
zea = {}
if a.sharing:
    f = open(a.sharing); h = f.readline().rstrip("\n").split("\t")
    for l in f:
        x = l.rstrip("\n").split("\t"); zea[x[0]] = x[h.index("zea_shared")]
mrna_status = {}
for l in open(a.gff):
    f_ = l.split("\t")
    if len(f_) > 8 and f_[2] == "mRNA":
        at = dict(kv.split("=", 1) for kv in f_[8].strip().split(";") if "=" in kv)
        mrna_status.setdefault(at["Parent"], at.get("orf_status", ""))
rows = []
with open(a.out, "w") as o:
    o.write("gene\tstrand\tn_cds\tcds_len\tmult3\tstarts_ATG\tends_stop\tinternal_stops\tclean\tfirst_codon\tlast_codon\torf_status\tzea_shared\n")
    for g in genes:
        d = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz"))); R0, R = d["R0"], d["ref"]
        ann = GFF[g]; c = model_check(cds_seq(ann, lambda q: R[q - R0]))
        rows.append((g, ann, c))
        o.write(f"{g}\t{ann['strand']}\t{len(ann['cds'])}\t{c['len']}\t{int(c['mult3'])}\t{int(c['atg'])}\t{int(c['stop_end'])}\t{c['internal_stops']}\t{int(c['clean'])}\t{c['first']}\t{c['last']}\t{mrna_status.get(g, '')}\t{zea.get(g, 'NA')}\n")
random.seed(1); show = [r for r in rows if r[0] in a.show.split(",")] + random.sample(rows, a.n_random)
for g, ann, c in show:
    pr = c["protein"]; stops = [i + 1 for i, x in enumerate(pr) if x == "*"]
    print(f"{g} {ann['strand']} CDS {c['len']} bp ({len(ann['cds'])} exons) mult3={c['mult3']} first={c['first']} last={c['last']} stops at codons {stops[:6]} status={mrna_status.get(g)} clean={c['clean']}")
    print(f"   protein {pr[:40]}...{pr[-15:]}")
import collections
n = len(rows); cl = sum(r[2]["clean"] for r in rows)
print(f"\nmodels {n}; clean {cl}; mult3 {sum(r[2]['mult3'] for r in rows)}; ATG {sum(r[2]['atg'] for r in rows)}; ends stop {sum(r[2]['stop_end'] for r in rows)}; no internal stop {sum(r[2]['internal_stops'] == 0 for r in rows)}")
for st in ("complete", "repaired"):
    s = [r for r in rows if mrna_status.get(r[0]) == st]
    print(f"  orf_status {st}: {len(s)}, clean {sum(r[2]['clean'] for r in s)}, ATG {sum(r[2]['atg'] for r in s)}")
for z in ("1", "0"):
    s = [r for r in rows if zea.get(r[0]) == z]
    print(f"  zea_shared {z}: {len(s)}, clean {sum(r[2]['clean'] for r in s)}")
print("  strand x ATG:", collections.Counter((r[1]["strand"], r[2]["atg"]) for r in rows))
