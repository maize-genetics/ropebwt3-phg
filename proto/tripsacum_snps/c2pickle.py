#!/usr/bin/env python3
"""Convert `ropebwt3 regsnp` output (PREFIX.calls.tsv, .intervals.tsv, .cells.tsv) into the per-gene pickles of
align_call.py, so merge.py / metrics.py / discordance.py run unchanged.

    c2pickle.py --prefix PREFIX --bed regions.bed --gff REF.gff --assemblies assemblies_fasta.tsv --fai-dir FAI --out DIR

Haplotype window sequence (hapseq) is re-read from the FASTA (contig, interval, orientation from cells.tsv); blocks are
regsnp's region-clipped blocks (reference start relative to the region, start in the oriented window, cigar).
"""
import argparse, collections, gzip, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, Fasta, read_assemblies, read_gff, revcomp
ap = argparse.ArgumentParser()
for x in ("prefix", "bed", "gff", "assemblies", "fai-dir", "out"): ap.add_argument("--" + x, required=True)
a = ap.parse_args()
ASM = read_assemblies(a.assemblies); names = [n for n, f in ASM]
FA = {}
def fa(n):
    if n not in FA: FA[n] = Fasta(dict(ASM)[n], n, a.fai_dir)
    return FA[n]
regs = [l.rstrip("\n").split("\t") for l in open(a.bed)]
GFF = read_gff(a.gff, {r[3] for r in regs})
calls = collections.defaultdict(list); ivs = collections.defaultdict(list); cells = {}
f = open(a.prefix + ".calls.tsv"); f.readline()
for l in f:
    x = l.rstrip("\n").split("\t")
    calls[(x[0], x[1])].append((int(x[3]) - 1, x[4], x[5], x[6], int(x[7]), x[8], x[9] if x[6] == "INS" else ""))
f = open(a.prefix + ".intervals.tsv"); f.readline()
for l in f:
    x = l.rstrip("\n").split("\t"); ivs[(x[0], x[1])].append((int(x[3]) - 1, int(x[4])))
f = open(a.prefix + ".cells.tsv"); h = f.readline().rstrip("\n").split("\t")
for l in f:
    x = dict(zip(h, l.rstrip("\n").split("\t"))); cells[(x["region"], x["assembly"])] = x
os.makedirs(os.path.join(a.out, "genes"), exist_ok=True)
rf = fa(REF)
for chrom, s, e, g in regs:
    R0, R1 = int(s), int(e); ctg = chrom if chrom in rf.idx else f"{REF}_{chrom}"
    R = rf.fetch(ctg, R0, R1)
    out = dict(gene=g, chrom=chrom, R0=R0, R1=R1, ref=R, strand=GFF[g]["strand"], haps={})
    for n in names:
        c = cells.get((g, n), {}); st = c.get("status", "absent")
        status = "aligned" if st in ("aligned", "ref") else st
        rec = dict(status=status, variants=[], intervals=[], blocks=[], hapseq="", mode=st, n_masked=0)
        if st in ("aligned", "ref", "partial"):
            I0, I1 = int(c["interval_start"]), int(c["interval_end"])
            H = fa(n).fetch(c["contig"], I0, I1)
            if c["orientation"] == "-": H = revcomp(H)
            rec["hapseq"] = H; rec["strand"] = c["orientation"]; rec["contig"] = c["contig"]; rec["ws"] = I0; rec["we"] = I1
            for b in c["blocks"].split(";") if c["blocks"] else []:
                rs, hs, cig = b.split(":"); rec["blocks"].append((int(rs), int(hs), cig))
            rec["variants"] = sorted(calls.get((g, n), []))
            rec["intervals"] = sorted(ivs.get((g, n), []))
        out["haps"][n] = rec
    with gzip.open(os.path.join(a.out, "genes", g + ".pkl.gz"), "wb", compresslevel=1) as o: pickle.dump(out, o)
print(f"{len(regs)} regions written to {a.out}/genes")
