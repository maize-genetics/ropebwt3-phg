#!/usr/bin/env python3
"""Per-class statistics straight from regsnp outputs (intervals.tsv, sites.tsv, geno.npy, geno.names): UMR cores against
gene introns, exons and flanks.

    class_stats.py --prefix REGSNP_PREFIX --regions regions.bed --umr umr_core.bed --gff REF.gff --out FILE

Classes per reference position (first choices): UMR = UMR core (any class; also reported for intergenic UMRs alone);
otherwise exon (CDS or UTR of any GFF gene), intron (inside a gene span), flank (outside gene spans).
Per class, over the 24 full assemblies: aligned share (interval bp / class bp); SNP pi (pairs of haplotypes with
different alleles over pairs, summed over SNP positions, divided by class positions with >= 2 haplotypes aligned);
for UMR cores: haplotypes per region (>= 50% of the core aligned). Gamete discordance per kb: per region, T020 closest
pair (regions where all three pairs have >= 1 kb joint) and each T007 gamete with its nearer parent copy (fewer events per kb over the region); site events (rows grouped
by position and type; one event per site) and jointly aligned bp counted per class. With <DIV> rows ("DIV" mode) a block
cluster is one event at its start, ordinary rows inside it are skipped, and typed spans count as aligned.
"""
import argparse, collections, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_gff, T066, REF
ap = argparse.ArgumentParser()
for x in ("prefix", "regions", "umr", "gff", "out"): ap.add_argument("--" + x, required=True)
a = ap.parse_args()
names = [l.strip() for l in open(a.prefix + ".geno.names")]; NI = {n: i for i, n in enumerate(names)}
FULL = [NI[n] for n in names if n not in T066]
Gm = np.load(a.prefix + ".geno.npy", mmap_mode="r")
GFF = read_gff(a.gff)
genes_by = collections.defaultdict(list)
for g, d in GFF.items(): genes_by[d["chrom"]].append(d)
umr = collections.defaultdict(list)
for l in open(a.umr):
    c, s, e, i, cl = l.rstrip("\n").split("\t"); umr[c].append((int(s), int(e), cl))
class Grouped:
    def __init__(s, fn): s.f = open(fn); s.f.readline(); s.buf = s.f.readline()
    def take(s, col, val):
        out = []
        while s.buf and s.buf.split("\t")[col] == val: out.append(s.buf.rstrip("\n").split("\t")); s.buf = s.f.readline()
        return out
GI = Grouped(a.prefix + ".intervals.tsv"); GS = Grouped(a.prefix + ".sites.tsv")
CL = ["UMR", "UMR_intergenic", "exon", "intron", "flank"]
st = {m: collections.Counter() for m in ("noDIV", "DIV")}; hpr = []
T20 = (NI["Td-C062-T020"], NI["C070-T020"], NI["C076-T020"]); T7 = [NI[n] for n in ("C011-T007", "C023-T007", "C027-T007", "C050-T007")]; COP = (NI["T007p-copy1"], NI["T007p-copy2"])
for l in open(a.regions):
    chrom, s0, e0, rn = l.rstrip("\n").split("\t"); s0, e0 = int(s0), int(e0); L = e0 - s0
    cls = np.full(L, 4, np.int8)                                   # 4 flank, 3 intron, 2 exon, 0 UMR
    for d in genes_by[chrom]:
        if d["end"] <= s0 or d["start0"] >= e0: continue
        x, y = max(d["start0"], s0) - s0, min(d["end"], e0) - s0; sub = cls[x:y]; sub[sub == 4] = 3
        for k in ("cds", "utr5", "utr3"):
            for s, e in d[k]:
                x, y = max(s, s0) - s0, min(e, e0) - s0
                if x < y: cls[x:y] = 2
    uig = np.zeros(L, bool); cores = []
    for s, e, c in umr[chrom]:
        if e <= s0 or s >= e0: continue
        x, y = max(s, s0) - s0, min(e, e0) - s0; cls[x:y] = 0; cores.append((x, y))
        if c == "intergenic": uig[x:y] = True
    masks = {"UMR": cls == 0, "UMR_intergenic": uig, "exon": cls == 2, "intron": cls == 3, "flank": cls == 4}
    cov = np.zeros((len(names), L), bool)
    for x in GI.take(0, rn): cov[NI[x[1]], int(x[3]) - 1 - s0:int(x[4]) - s0] = True
    rows = GS.take(8, rn)
    div = [(int(r[0]), int(r[2]) - 1 - s0, int(r[6])) for r in rows if r[5] == "DIV"]
    typed = np.zeros((len(names), L), bool)
    for sid, p, ln in div:
        g = np.asarray(Gm[sid]);
        for j in range(len(names)):
            if g[j] != -1: typed[j, max(0, p):p + ln] = True
    for c in CL: st["noDIV"][(c, "bp")] += int(masks[c].sum())
    for j in FULL:
        for c in CL: st["noDIV"][(c, "aln")] += int((cov[j] & masks[c]).sum()); st["DIV"][(c, "aln")] += int(((cov[j] | typed[j]) & masks[c]).sum())
    for x, y in cores: hpr.append(int(sum(1 for j in range(len(names)) if cov[j, x:y].mean() >= 0.5)))
    # SNP pi over FULL
    nd = cov[FULL].sum(0); ok = nd >= 2
    for c in CL: st["noDIV"][(c, "pisites")] += int((ok & masks[c]).sum())
    snp = collections.defaultdict(list)
    for r in rows:
        if r[5] == "SNP": snp[int(r[2]) - 1 - s0].append(int(r[0]))
    for p, ids in snp.items():
        if p < 0 or p >= L or not ok[p]: continue
        gg = np.asarray(Gm[ids])[:, FULL]
        tok = []
        for j in range(len(FULL)):
            if not cov[FULL[j], p]: continue
            col = gg[:, j]
            if (col == 1).any(): tok.append(int(np.argmax(col == 1)) + 1)
            elif (col == 0).all(): tok.append(0)
        n = len(tok)
        if n < 2: continue
        cnt = collections.Counter(tok); pairs = n * (n - 1) / 2; dif = (pairs - sum(v * (v - 1) / 2 for v in cnt.values())) / pairs
        for c in CL:
            if masks[c][p]: st["noDIV"][(c, "pidiff")] += dif
    # gamete discordance per class
    for mode in ("noDIV", "DIV"):
        sp = cov | typed if mode == "DIV" else cov
        grp = collections.defaultdict(list)
        dspans = [(p, p + ln) for _, p, ln in div] if mode == "DIV" else []
        for r in rows:
            p = int(r[2]) - 1 - s0
            if r[5] == "DIV":
                if mode == "DIV": grp[("DIV", p, int(r[6]))].append(int(r[0]))
                continue
            if mode == "DIV" and any(x <= p < y for x, y in dspans): continue
            grp[(p, r[5])].append(int(r[0]))
        gk = list(grp); gp = np.array([k[1] if k[0] == "DIV" else k[0] for k in gk]) if gk else np.zeros(0, int)
        gg = {k: np.asarray(Gm[v]) for k, v in grp.items()}
        def tok(k, j):
            col = gg[k][:, j]
            if (col == -1).any(): return None
            if (col == 1).any(): return int(np.argmax(col == 1))
            return "ref" if (col == 0).all() else "other"
        def ev(A, B):
            J = sp[A] & sp[B]; L_ = int(J.sum())
            if L_ < 1000: return None
            e = np.zeros(len(gk), bool)
            for i, k in enumerate(gk):
                p = gp[i]
                if 0 <= p < L and J[p]:
                    ta, tb = tok(k, A), tok(k, B); e[i] = ta is not None and tb is not None and ta != tb
            return e, J
        def add(lab, res):
            e, J = res
            for c in CL:
                st[mode][(lab, c, "bp")] += int((J & masks[c]).sum())
                st[mode][(lab, c, "ev")] += int(sum(1 for i in np.where(e)[0] if 0 <= gp[i] < L and masks[c][gp[i]]))
        r20 = [ev(T20[i], T20[k]) for i in range(3) for k in range(i + 1, 3)]
        if all(x is not None for x in r20): add("T020", min(r20, key=lambda x: x[0].sum() / x[1].sum()))   # all three pairs >= 1 kb, as in discordance.py
        for gm in T7:
            rr = [x for x in (ev(gm, cp) for cp in COP) if x]
            if rr: add("T007", min(rr, key=lambda x: x[0].sum() / x[1].sum()))
OUT = open(a.out, "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
P(f"run {a.prefix}")
P("class\tbp\taligned share (24 full) noDIV / with <DIV> typed\tSNP pi\tT020 closest pair per kb noDIV / DIV\tT007 nearer copy per kb noDIV / DIV")
for c in CL:
    b = st["noDIV"][(c, "bp")]
    def rate(m, lab): return st[m][(lab, c, "ev")] / max(1, st[m][(lab, c, "bp")] / 1000)
    P(f"{c}\t{b}\t{st['noDIV'][(c, 'aln')] / max(1, b * len(FULL)):.4f} / {st['DIV'][(c, 'aln')] / max(1, b * len(FULL)):.4f}\t{st['noDIV'][(c, 'pidiff')] / max(1, st['noDIV'][(c, 'pisites')]):.5f}\t"
      f"{rate('noDIV', 'T020'):.4f} / {rate('DIV', 'T020'):.4f}\t{rate('noDIV', 'T007'):.4f} / {rate('DIV', 'T007'):.4f}")
P(f"UMR cores: {len(hpr)}; haplotypes per UMR (>= 50% of the core aligned, of 27): mean {np.mean(hpr):.2f}, median {np.median(hpr):.0f}")
OUT.close()
