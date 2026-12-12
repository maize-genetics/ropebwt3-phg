#!/usr/bin/env python3
"""Genome-wide summary of one or more regsnp runs, straight from their outputs (no pickles).

    gw_summary.py --run LABEL=PREFIX [--run LABEL=PREFIX ...] --out FILE [--max-len 100]

Per run (first choices, none calibrated):
  joint rows by type (PREFIX.sites.tsv: SNP, del, ins, DEL, INS, DIV);
  aligned share over the 24 full assemblies (interval bp / region bp x haplotypes; T066 gametes and the reference left out);
  haplotypes per region (>= 50% of the region aligned, of all haplotypes, reference included);
  clustered-SNP share: per-haplotype SNP calls (PREFIX.calls.tsv) with >= 10 other SNP calls of the same haplotype
    within +-50 bp (asmqc's definition), over all SNP calls;
  indel length spectrum: joint rows of type del / ins / DEL / INS by length 1 .. --max-len (rows longer are pooled);
    lengths of DEL / INS rows are the length column, del / ins the reference / alt difference.
"""
import argparse, bisect, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, T066
ap = argparse.ArgumentParser()
ap.add_argument("--run", action="append", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--max-len", type=int, default=100)
a = ap.parse_args()
res = {}
for spec in a.run:
    lab, pre = spec.split("=", 1)
    types = collections.Counter(); spec_d = collections.Counter(); spec_i = collections.Counter()
    with open(pre + ".sites.tsv") as f:
        h = f.readline().rstrip("\n").split("\t"); it, il, ir, ia = h.index("type"), h.index("length"), h.index("ref"), h.index("alt")
        for l in f:
            x = l.rstrip("\n").split("\t"); t = x[it]; types[t] += 1
            if t in ("del", "DEL"): spec_d[min(int(x[il]) if t == "DEL" else len(x[ir]) - len(x[ia]), a.max_len + 1)] += 1
            elif t in ("ins", "INS"): spec_i[min(int(x[il]) if t == "INS" else len(x[ia]) - len(x[ir]), a.max_len + 1)] += 1
    reg = {}; alb = collections.Counter(); per = collections.defaultdict(int)
    with open(pre + ".intervals.tsv") as f:
        f.readline()
        for l in f:
            r, asm, c, s, e = l.rstrip("\n").split("\t"); per[(r, asm)] += int(e) - int(s)
            if asm == REF: reg[r] = reg.get(r, 0) + int(e) - int(s)
    haps = set(asm for _, asm in per); full = [x for x in haps if x != REF and x not in T066]
    al = sum(v for (r, asm), v in per.items() if asm in full); tot = sum(reg.values()) * len(full)
    hpr = collections.Counter(r for (r, asm), v in per.items() if reg.get(r) and v >= 0.5 * reg[r])
    snps = collections.defaultdict(list)
    with open(pre + ".calls.tsv") as f:
        h = f.readline().rstrip("\n").split("\t"); ia, ic, ip, it = h.index("assembly"), h.index("chrom"), h.index("pos"), h.index("type")
        for l in f:
            x = l.rstrip("\n").split("\t")
            if x[it] == "SNP": snps[(x[ia], x[ic])].append(int(x[ip]))
    n = cl = 0
    for v in snps.values():
        v = sorted(set(v)); n += len(v)
        for p in v:
            if bisect.bisect_right(v, p + 50) - bisect.bisect_left(v, p - 50) - 1 >= 10: cl += 1
    res[lab] = dict(types=types, aligned=al / max(1, tot), hpr=sum(hpr[r] for r in reg) / max(1, len(reg)), clustered=cl / max(1, n), nsnp=n, d=spec_d, i=spec_i)
with open(a.out, "w") as o:
    labs = list(res)
    o.write("item\t" + "\t".join(labs) + "\n")
    for t in ("SNP", "del", "ins", "DEL", "INS", "DIV"): o.write(f"rows_{t}\t" + "\t".join(str(res[x]["types"][t]) for x in labs) + "\n")
    o.write("rows_total\t" + "\t".join(str(sum(res[x]["types"].values())) for x in labs) + "\n")
    o.write("aligned_share_full\t" + "\t".join(f"{res[x]['aligned']:.4f}" for x in labs) + "\n")
    o.write("haps_per_region_50pct\t" + "\t".join(f"{res[x]['hpr']:.2f}" for x in labs) + "\n")
    o.write("snp_calls_per_hap\t" + "\t".join(str(res[x]["nsnp"]) for x in labs) + "\n")
    o.write("clustered_snp_share\t" + "\t".join(f"{res[x]['clustered']:.4f}" for x in labs) + "\n")
    for L in range(1, a.max_len + 2):
        nm = f">{a.max_len}" if L > a.max_len else str(L)
        o.write(f"del_len_{nm}\t" + "\t".join(str(res[x]["d"][L]) for x in labs) + "\n")
    for L in range(1, a.max_len + 2):
        nm = f">{a.max_len}" if L > a.max_len else str(L)
        o.write(f"ins_len_{nm}\t" + "\t".join(str(res[x]["i"][L]) for x in labs) + "\n")
print(open(a.out).read(), end="")
