#!/usr/bin/env python3
"""Convert `ropebwt3 regsnp` output (PREFIX.calls.tsv, .intervals.tsv, .cells.tsv) into the per-gene pickles of
align_call.py, so merge.py / metrics.py / discordance.py run unchanged.

    c2pickle.py --prefix PREFIX --bed regions.bed --gff REF.gff --assemblies assemblies_fasta.tsv --fai-dir FAI --out DIR

Haplotype window sequence (hapseq) is re-read from the FASTA (contig, interval, orientation from cells.tsv); blocks are
regsnp's region-clipped blocks (reference start relative to the region, start in the oriented window, cigar).
"""
import argparse, collections, gzip, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, Fasta, read_assemblies, read_gff, revcomp, parse_cigar, need, subtract_positions
ap = argparse.ArgumentParser()
for x in ("prefix", "bed", "gff", "assemblies", "fai-dir", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--gene-bed", default="", help="per-gene regions (chrom start end gene unit); --bed then holds merged units and each gene gets the unit's results clipped to its own region")
a = ap.parse_args()
ASM = read_assemblies(a.assemblies); names = [n for n, f in ASM]
FA = {}
def fa(n):
    if n not in FA: FA[n] = Fasta(dict(ASM)[n], n, a.fai_dir)
    return FA[n]
regs = [l.rstrip("\n").split("\t") for l in open(a.bed)]
units = {r[3]: (int(r[1]), int(r[2])) for r in regs}
if a.gene_bed:
    regs_out = [l.rstrip("\n").split("\t") for l in open(a.gene_bed)]     # chrom start end gene unit
else:
    regs_out = [r + [r[3]] for r in regs]
GFF = read_gff(a.gff, {r[3] for r in regs_out})
def clip_blocks(blocks, U0, G0, G1):
    """Blocks (reference start relative to the unit, start in the window, cigar) clipped to [G0, G1) and re-based on G0."""
    out = []
    for rs, hs, cig in blocks:
        r = U0 + rs; q = hs; ops = []; br = bq = None
        for n, op in parse_cigar(cig):
            if op == "I":
                if br is not None and G0 < r < G1: ops.append(f"{n}I")
                q += n; continue
            s0, e0 = max(r, G0), min(r + n, G1)
            if s0 < e0:
                if br is None: br = s0; bq = q + (0 if op == "D" else s0 - r)
                ops.append(f"{e0 - s0}{op}")
            r += n
            if op != "D": q += n
        if br is not None and ops: out.append((br - G0, bq, "".join(ops)))
    return out
class Grouped:
    """Lines of a regsnp output file, grouped by region (regsnp writes tasks in region order)."""
    def __init__(self, fn):
        self.f = open(fn); self.h = self.f.readline().rstrip("\n").split("\t"); self.buf = self.f.readline()
    def take(self, region):
        out = []
        while self.buf and self.buf.split("\t", 1)[0] == region:
            out.append(self.buf.rstrip("\n").split("\t")); self.buf = self.f.readline()
        return out
GC, GI, GS = Grouped(a.prefix + ".calls.tsv"), Grouped(a.prefix + ".intervals.tsv"), Grouped(a.prefix + ".cells.tsv")
by_unit = collections.defaultdict(list)
for r in regs_out: by_unit[r[4]].append(r)
os.makedirs(os.path.join(a.out, "genes"), exist_ok=True)
rf = fa(REF)
for ur in regs:
    u = ur[3]; calls = collections.defaultdict(list); ivs = collections.defaultdict(list); cells = {}
    for x in GC.take(u): calls[(x[0], x[1])].append((int(x[3]) - 1, x[4], x[5], x[6], int(x[7]), x[8], x[9] if x[6] == "INS" else ""))
    for x in GI.take(u): ivs[(x[0], x[1])].append((int(x[3]) - 1, int(x[4])))
    for x in GS.take(u): cells[(x[0], x[1])] = dict(zip(GS.h, x))
    for chrom, s, e, g, u in by_unit[u]:
        R0, R1 = int(s), int(e); U0 = units[u][0]; ctg = chrom if chrom in rf.idx else f"{REF}_{chrom}"
        R = rf.fetch(ctg, R0, R1)
        out = dict(gene=g, chrom=chrom, R0=R0, R1=R1, ref=R, strand=GFF[g]["strand"] if g in GFF else ".", haps={})
        for n in names:
            c = cells.get((u, n), {}); st = c.get("status", "absent")
            status = "aligned" if st in ("aligned", "ref", "aligned_fb") else "partial" if st == "partial_fb" else st
            rec = dict(status=status, variants=[], intervals=[], blocks=[], hapseq="", mode=st, n_masked=0)
            if st in ("aligned", "ref", "partial", "aligned_fb", "partial_fb"):
                I0, I1 = int(c["interval_start"]), int(c["interval_end"])
                H = fa(n).fetch(c["contig"], I0, I1)
                if c["orientation"] == "-": H = revcomp(H)
                rec["hapseq"] = H; rec["strand"] = c["orientation"]; rec["contig"] = c["contig"]; rec["ws"] = I0; rec["we"] = I1
                bl = [(int(b.split(":")[0]), int(b.split(":")[1]), b.split(":")[2]) for b in c["blocks"].split(";")] if c["blocks"] else []
                rec["blocks"] = clip_blocks(bl, U0, R0, R1) if (U0, units[u][1]) != (R0, R1) else bl
                ivu = sorted(ivs.get((u, n), [])); iv = sorted((max(x, R0), min(y, R1)) for x, y in ivu if max(x, R0) < min(y, R1))
                if (U0, units[u][1]) != (R0, R1):   # calls straddling this gene's region ends: their span leaves the interval
                    cut = [q for v in calls.get((u, n), []) for lo, hi in [need(v)] if (lo < R0 < hi or lo < R1 < hi) for q in range(max(lo, R0), min(hi, R1))]
                    if cut: iv = subtract_positions(iv, cut)
                rec["intervals"] = iv
                rec["variants"] = sorted(v for v in calls.get((u, n), []) if any(x <= need(v)[0] and need(v)[1] <= y for x, y in rec["intervals"]))
            out["haps"][n] = rec
        with gzip.open(os.path.join(a.out, "genes", g + ".pkl.gz"), "wb", compresslevel=1) as o: pickle.dump(out, o)
print(f"{len(regs_out)} regions written to {a.out}/genes")
