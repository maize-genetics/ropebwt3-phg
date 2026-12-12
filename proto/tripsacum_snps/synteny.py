#!/usr/bin/env python3
"""Synteny check of located copies with the panel lift (ropebwt3 lift, "second SSA"); cells that fail are written with
an empty in-place cluster (align_call.py then reports them as no_cluster = missing).

    synteny.py --lift panel.k50_s200.lift --lens panel.len.txt --cells cells.tsv --genes pilot_genes.tsv --gff REF.gff \
        --out cells_syntenic.tsv

Lift file (lift.c rb3_lift_dump): "LIFT\\1", int64 n_seq, int64 n_pt, int64 off[n_seq+1], then n_pt records
{int64 cpos, int64 rpos, int32 csid, int32 rsid} sorted by (csid, cpos); sequence index = line order of panel.len.txt;
both positions are forward-strand starts of a 50-mer that is single copy in the reference and occurs <= 27 times in the
panel (one point per carrier occurrence; reference k-mers every 200 bp). Orientation is not stored: it is inferred.
Rule (first choices): reference flank windows of --win (50 kb) left of the gene start and right of the gene end;
anchors = lift points of the copy's carrier contig with rsid = the gene's chromosome and rpos in a flank window; per
side the --nearest (3) anchors by reference distance d. Under one orientation (forward: left anchors before the copy,
right anchors after it; reverse: swapped) an anchor is consistent when it is on its side of the copy (overlap of
--edge 1 kb plus the cluster's excess length over the gene allowed, since k-mer hits nearby can stretch the cluster) and within 2 d + --slack (20 kb) of the copy edge (room for flank indels; distance is not otherwise
tested, order is). Pass if for some orientation >= 2 consistent on each side, or >= 3 in total with >= 1 on each side.
Taking the nearest anchors is what rejects a tandem paralog: anchors between it and the true locus are on the wrong
side. The reference haplotype has no
lift points (carriers only): it passes when the copy overlaps its own gene span +/- slack.
"""
import argparse, sys, os, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, read_gff
ap = argparse.ArgumentParser()
for x in ("lift", "lens", "cells", "genes", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--win", type=int, default=50000); ap.add_argument("--slack", type=int, default=20000)
ap.add_argument("--search", type=int, default=500000); ap.add_argument("--nearest", type=int, default=3); ap.add_argument("--edge", type=int, default=1000)
a = ap.parse_args()
hdr = open(a.lift, "rb").read(21); assert hdr[:5] == b"LIFT\x01"
n_seq, n_pt = np.frombuffer(hdr[5:21], np.int64)
off = np.fromfile(a.lift, np.int64, count=n_seq + 1, offset=21)
dt = np.dtype([("cpos", "<i8"), ("rpos", "<i8"), ("csid", "<i4"), ("rsid", "<i4")])
pt = np.memmap(a.lift, dt, "r", offset=21 + 8 * (n_seq + 1), shape=(n_pt,))
names = [l.split("\t")[0] for l in open(a.lens)]; sidx = {n: i for i, n in enumerate(names)}; assert len(names) == n_seq
genes = set(l.split("\t")[0].strip() for l in open(a.genes)) - {"gene"}
GFF = read_gff(a.gff, genes)
cpos_cache = {}
def carrier(csid):
    if csid not in cpos_cache: cpos_cache[csid] = np.asarray(pt["cpos"][off[csid]:off[csid + 1]])
    return cpos_cache[csid]

def check(g, ctg, cs, ce, asm):
    d = GFF[g]; Rs, Re = d["start0"], d["end"]; chrom = d["chrom"]
    if asm == REF: return (ctg.endswith("_" + chrom) and cs < Re + a.slack and ce > Rs - a.slack), (0, 0, "self")
    csid = sidx[ctg]; rsid = sidx[f"{REF}_{chrom}"]; cp = carrier(csid)
    i0 = np.searchsorted(cp, cs - a.search); i1 = np.searchsorted(cp, ce + a.search)
    seg = pt[off[csid] + i0:off[csid] + i1]
    seg = seg[seg["rsid"] == rsid]
    r = seg["rpos"]; c = seg["cpos"]
    best = None
    L = (r >= Rs - a.win) & (r < Rs); R_ = (r >= Re) & (r < Re + a.win)
    rl, cl_ = r[L], c[L]; rr, cr = r[R_], c[R_]
    ol = np.argsort(Rs - rl)[:a.nearest]; orr = np.argsort(rr - Re)[:a.nearest]   # nearest anchors by reference distance
    dl = (Rs - rl)[ol]; dr = (rr - Re)[orr]; pl = cl_[ol]; pr = cr[orr]
    ed = a.edge + max(0, (ce - cs) - (Re - Rs))           # the cluster can be longer than the copy (k-mer hits nearby)
    for ori in (1, -1):
        if ori == 1:   # left anchors before the copy, right anchors after it
            okl = (pl < cs + ed) & (cs - pl <= 2 * dl + a.slack); okr = (pr > ce - ed) & (pr - ce <= 2 * dr + a.slack)
        else:
            okl = (pl > ce - ed) & (pl - ce <= 2 * dl + a.slack); okr = (pr < cs + ed) & (cs - pr <= 2 * dr + a.slack)
        nl, nr = int(okl.sum()), int(okr.sum())
        ok = (nl >= 2 and nr >= 2) or (nl + nr >= 3 and nl >= 1 and nr >= 1)
        if best is None or (ok, nl + nr) > (best[0], best[1][0] + best[1][1]): best = (ok, (nl, nr, "+" if ori == 1 else "-"))
    return best

st = collections.Counter(); per = collections.Counter(); fails = []
with open(a.cells) as f, open(a.out, "w") as o, open(a.out + ".synteny.tsv", "w") as o2:
    o.write(f.readline()); o2.write("gene\tassembly\tpass\tleft_anchors\tright_anchors\torientation\n")
    for l in f:
        x = l.rstrip("\n").split("\t")
        if x[0] not in genes: continue
        if not x[8]: o.write(l); st["no_cluster"] += 1; continue
        ok, (nl, nr, ori) = check(x[0], x[8], int(x[9]), int(x[10]), x[1])
        o2.write(f"{x[0]}\t{x[1]}\t{int(ok)}\t{nl}\t{nr}\t{ori}\n")
        st["pass" if ok else "fail"] += 1; per[(x[1], ok)] += 1
        if not ok: x[8] = ""; x[9] = ""; x[10] = ""; fails.append((x[0], x[1]))
        o.write("\t".join(x) + "\n")
print(dict(st), f"pass share of located cells {st['pass'] / max(1, st['pass'] + st['fail']):.4f}")
for n in sorted({k[0] for k in per}): print(f"  {n}\tpass {per[(n, True)]}\tfail {per[(n, False)]}")
