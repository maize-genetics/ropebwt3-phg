#!/usr/bin/env python3
"""Classify out-of-frame CDS indels of a gene set (default: clean models, orf_status complete, zea_shared 1).

    cds_indels.py --in PILOT_DIR --models gene_models.tsv --gff REF.gff --assemblies assemblies_fasta.tsv --n 60 --seed 1

Per out-of-frame CDS indel row (sites.tsv + geno.npz), first choices:
  homopolymer: inserted/deleted bases all one base touching a reference run of it >= 5; simple repeat: sites.tsv flag;
  private: one carrier haplotype; shared across plants: carriers from >= 2 plants (plants below);
  compensating: every carrier also carries another CDS indel in the same CDS segment within 30 bp (anchor distance)
    with the summed length change a multiple of 3;
  near boundary: anchor within 6 bp of a CDS segment end.
Plants: Florida a+b; C062-T020, C070-T020, C076-T020 (T020); Pete2 hap1+2; T007p copies + four T007 gametes (T007);
three T066p gametes (T066); every other haplotype its own plant.
"""
import argparse, collections, os, random, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_gff, read_assemblies
ap = argparse.ArgumentParser()
for x in ("in", "models", "gff", "assemblies"): ap.add_argument("--" + x, required=True)
ap.add_argument("--out-tsv", default=""); ap.add_argument("--n", type=int, default=60); ap.add_argument("--seed", type=int, default=1); ap.add_argument("--zea", default="1")
a = ap.parse_args()
names = [n for n, f in read_assemblies(a.assemblies)]
def plant(n):
    if n.startswith("Td-FL"): return "FL"
    if n.endswith("T020"): return "T020"
    if n.startswith("Td-Pete2"): return "Pete2"
    if n.startswith("T007p") or n.endswith("-T007"): return "T007"
    if n.startswith("T066p"): return "T066"
    return n
PL = [plant(n) for n in names]
f = open(a.models); h = f.readline().rstrip("\n").split("\t"); keep = set()
for l in f:
    x = dict(zip(h, l.rstrip("\n").split("\t")))
    if x["clean"] == "1" and x["orf_status"] == "complete" and (a.zea == "any" or x["zea_shared"] == a.zea): keep.add(x["gene"])
GFF = read_gff(a.gff, keep)
G = np.load(os.path.join(a.__dict__["in"], "geno.npz"))["geno"]
rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(a.__dict__["in"], "sites.tsv"))]; hd = rows[0]; rows = rows[1:]
ix = {k: i for i, k in enumerate(hd)}
cds = [r for r in rows if r[ix["gene"]] in keep and r[ix["region_class"]] == "CDS" and r[ix["type"]] != "SNP"]
# reference sequence for homopolymer test: from the gene pickles
import gzip, pickle
REFS = {}
def refseq(g):
    if g not in REFS:
        d = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz"))); REFS[g] = (d["R0"], d["ref"])
    return REFS[g]
def change(r):
    L = int(r[ix["length"]]); return L if r[ix["type"]] in ("ins", "INS") else -L
def homopolymer(r):
    if r[ix["type"]] not in ("ins", "del"): return False
    seq = r[ix["ref"]][1:] if r[ix["type"]] == "del" else r[ix["alt"]][1:]
    if len(set(seq)) != 1: return False
    R0, R = refseq(r[ix["gene"]]); p = int(r[ix["pos"]]) - R0          # 0-based anchor = pos-1; first affected base = pos
    for m in re.finditer(r"A{5,}|C{5,}|G{5,}|T{5,}", R):
        if m.start() <= p + 1 and m.end() >= p - 1 + 1 and m.group()[0] == seq[0] and m.start() <= p + len(seq) and m.end() >= p: return True
    return False
seg_of = {}
for g in keep:
    for s, e in GFF[g]["cds"]: seg_of.setdefault(g, []).append((s, e))
def segment(g, pos0):
    for s, e in seg_of.get(g, []):
        if s - 1 <= pos0 < e: return (s, e)
    return None
bygene = collections.defaultdict(list)
for r in cds: bygene[r[ix["gene"]]].append(r)
res = []
for r in cds:
    sid = int(r[ix["site"]]); g = r[ix["gene"]]; col = G[sid]; car = [j for j in range(len(names)) if col[j] == 1]
    inframe = change(r) % 3 == 0
    pos0 = int(r[ix["pos"]]) - 1; seg = segment(g, pos0)
    comp = False
    if not inframe and car:
        comp = True
        for j in car:
            ok = False
            for q in bygene[g]:
                if q is r: continue
                if G[int(q[ix["site"]]), j] != 1: continue
                p2 = int(q[ix["pos"]]) - 1
                if abs(p2 - pos0) <= 30 and segment(g, p2) == seg and (change(r) + change(q)) % 3 == 0: ok = True; break
            if not ok: comp = False; break
    near = seg is not None and (pos0 - seg[0] <= 6 or seg[1] - 1 - pos0 <= 6)
    res.append(dict(r=r, inframe=inframe, homo=homopolymer(r), rep=r[ix["in_simple_repeat"]] == "1", n=len(car),
                    plants=len({PL[j] for j in car}), comp=comp, near=near, large=r[ix["type"]] in ("DEL", "INS")))
oof = [x for x in res if not x["inframe"]]
def tab(lst, title):
    c = collections.Counter()
    for x in lst:
        c["total"] += 1; c["homopolymer"] += x["homo"]; c["simple_repeat (incl. homopolymer)"] += x["rep"] or x["homo"]
        c["private (1 haplotype)"] += x["n"] == 1; c["shared, 1 plant"] += x["n"] > 1 and x["plants"] == 1; c["shared, >= 2 plants"] += x["plants"] >= 2
        c["no carrier with data (all 2/-1)"] += x["n"] == 0
        c["compensating pair"] += x["comp"]; c["within 6 bp of a CDS segment end"] += x["near"]; c["large (>= 50 bp)"] += x["large"]
        c["private homopolymer"] += x["n"] == 1 and x["homo"]
    print(f"\n{title}")
    for k in ("total", "homopolymer", "simple_repeat (incl. homopolymer)", "private (1 haplotype)", "shared, 1 plant", "shared, >= 2 plants", "no carrier with data (all 2/-1)", "compensating pair", "within 6 bp of a CDS segment end", "large (>= 50 bp)", "private homopolymer"):
        print(f"  {k}\t{c[k]}")
random.seed(a.seed); samp = random.sample(oof, min(a.n, len(oof)))
print(f"genes {len(keep)}; CDS indel rows {len(res)}; in frame {sum(x['inframe'] for x in res)} = {sum(x['inframe'] for x in res) / len(res):.3f}")
tab(samp, f"random {len(samp)} out-of-frame CDS indels (seed {a.seed})")
tab(oof, f"all {len(oof)} out-of-frame CDS indels")
n = len(res); inf = sum(x["inframe"] for x in res); cp = sum(x["comp"] for x in res)
print(f"\nin-frame share: as called {inf / n:.3f}; counting compensating pairs as in frame {(inf + cp) / n:.3f}")
ex = [x for x in res if not (x["n"] == 1 and x["homo"])]
print(f"excluding private homopolymer indels ({n - len(ex)} rows): {sum(x['inframe'] or x['comp'] for x in ex) / len(ex):.3f} (with compensating pairs in frame), {sum(x['inframe'] for x in ex) / len(ex):.3f} (without)")
sh = [x for x in res if x["plants"] >= 2]
print(f"only indels shared by >= 2 plants ({len(sh)} rows): in frame {sum(x['inframe'] for x in sh) / max(1, len(sh)):.3f}, with compensating {sum(x['inframe'] or x['comp'] for x in sh) / max(1, len(sh)):.3f}")
for x in samp[:8]:
    r = x["r"]; print("  e.g.", r[ix["gene"]], r[ix["chrom"]], r[ix["pos"]], r[ix["ref"]][:12], r[ix["alt"]][:12], "homo" if x["homo"] else "", f"carriers {x['n']} plants {x['plants']}", "comp" if x["comp"] else "", "near_end" if x["near"] else "")
if a.out_tsv:
    with open(a.out_tsv, "w") as o:
        o.write("site\tgene\tchrom\tpos\tref\talt\ttype\tlength\tin_frame\thomopolymer\tsimple_repeat\tcarriers\tplants\tcompensating\tnear_segment_end\n")
        for x in res:
            r = x["r"]; o.write("\t".join(map(str, [r[ix["site"]], r[ix["gene"]], r[ix["chrom"]], r[ix["pos"]], r[ix["ref"]], r[ix["alt"]], r[ix["type"]], r[ix["length"]],
                int(x["inframe"]), int(x["homo"]), int(x["rep"]), x["n"], x["plants"], int(x["comp"]), int(x["near"])])) + "\n")
