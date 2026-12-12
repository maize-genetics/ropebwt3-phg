#!/usr/bin/env python3
"""Second alignment target (trial): a small per-gene panel whose reference is one haplotype's located gene copies.

    target2_panel.py haps --cells RUN.cells.tsv --bed REGIONS.bed --assemblies ASM.tsv --fai-dir FAI --pad 10000 --out HAPDIR
    target2_panel.py ref  --cells RUN.cells.tsv --intervals RUN.intervals.tsv --bed REGIONS.bed --gff REF.gff \
        --assemblies ASM.tsv --fai-dir FAI --target NAME --pad 10000 --ref-name TGT --haps HAPDIR --out PANELDIR

Input is an existing regsnp run against the original reference (here the v2 pilot, Florida a): its cells.tsv gives,
per region x haplotype, the located copy (contig, window, orientation, alignment blocks).

haps: for every haplotype and region with a located copy (status aligned / partial / aligned_fb / partial_fb), the
      window +- PAD bp (clipped to the contig), native strand; padded windows on one contig that overlap or touch are
      merged into one cluster (no sequence twice: duplicated flanks make the lift anchors non-unique); clusters are
      grouped by the original chromosome of their first gene and concatenated in the assembly's own order (contig,
      position; native strand) with 1,000 N between them, into one contig NAME_chrN per original
      chromosome (regsnp keeps lift anchors only between equally named chromosomes); HAPDIR/NAME.fa,
      HAPDIR/windows.tsv lists the cells, their contig and offset (needs --bed for the original order). Cells without a located copy get no contig (missing, as before).
ref:  reference contigs REFNAME_chrN = the target haplotype's windows +- PAD, merged and concatenated as for haps
      (native strand and the target's own order, so every haplotype keeps its real orientation and order relative to
      the target; a gene whose copy is on '-' relative to the original reference gets the flipped strand); original reference coordinates are carried to the target contig
      through the target's own alignment blocks: inside a block exactly (common hpos rule); in an unaligned stretch
      between two blocks by linear interpolation; before the first / after the last block by the reference distance
      (first choices, uncalibrated). Region = the mapped original region ends, widened if needed to hold the mapped
      gene span; gene / mRNA / CDS / UTR features mapped the same way -> PANELDIR/genes.gff (one mRNA per gene).
      PANELDIR/regions.bed (chrom = chrN, so the FASTA contig is REFNAME_chrN), PANELDIR/assemblies.tsv
      (REFNAME first, then every haplotype FASTA of HAPDIR in the original order), PANELDIR/map.tsv (per region:
      target located? (0 also when no base of the gene span was aligned in the original run), orientation, window, pads, exactness of the mapped gene ends, target end to end over the gene in
      the original run = 'clean').
The alignment itself is regsnp, unchanged, on this panel (built with tests/build_toy_panel.sh).
"""
import argparse, collections, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import Fasta, read_assemblies, read_gff, revcomp
from contig_common import parse_blocks, hpos

LOCATED = ("aligned", "partial", "aligned_fb", "partial_fb", "ref")


def read_cells(path):
    f = open(path); h = f.readline().rstrip("\n").split("\t")
    for l in f: yield dict(zip(h, l.rstrip("\n").split("\t")))


def write_fa(fh, name, seq, w=80):
    fh.write(">" + name + "\n")
    for i in range(0, len(seq), w): fh.write(seq[i:i + w] + "\n")


def clen(fa, c):
    return fa.idx[c][0]


def clusters(items, pad, L):
    """items: (key, ws, we); padded windows [ws - pad, we + pad) clipped to [0, L), merged when they overlap or touch
    (so no sequence appears twice in the panel) -> list of (cs, ce, [keys])."""
    iv = sorted((max(0, ws - pad), min(L, we + pad), k) for k, ws, we in items); out = []
    for s, e, k in iv:
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e); out[-1][2].append(k)
        else: out.append([s, e, [k]])
    return out


SPACER = 1000                     # N between concatenated clusters (first choice)


def florida_order(bed):
    """region -> (chrom, start) on the original reference."""
    return {r[3]: (r[0], int(r[1])) for r in (l.rstrip("\n").split("\t") for l in open(bed))}


def concat(clist, fo, prefix):
    """clist: [(chrom, order key, seq, payload)] -> one contig PREFIX_chrom per original-reference chromosome, clusters
    in order of the key (the assembly's own contig and position) separated by SPACER N (regsnp keeps lift anchors only between equally named chromosomes, so
    the panel contigs carry the original chromosome names). Returns [(payload, contig, offset)]."""
    by = collections.defaultdict(list)
    for ch, key, seq, pay in clist: by[ch].append((key, seq, pay))
    out = []
    for ch in sorted(by):
        parts = []; off = 0
        for key, seq, pay in sorted(by[ch], key=lambda x: x[0]):
            if parts: parts.append("N" * SPACER); off += SPACER
            out.append((pay, f"{prefix}_{ch}", off)); parts.append(seq); off += len(seq)
        write_fa(fo, f"{prefix}_{ch}", "".join(parts))
    return out


def do_haps(a):
    ASM = read_assemblies(a.assemblies); os.makedirs(a.out, exist_ok=True); FO = florida_order(a.bed)
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in read_cells(a.cells):
        if c["status"] in LOCATED and c["contig"] not in (".", ""): by[c["assembly"]][c["contig"]].append(c)
    win = open(os.path.join(a.out, "windows.tsv"), "w")
    win.write("hap\tregion\tcontig\tasm_contig\tasm_start0\tasm_end\twin_start0\twin_end\torientation\tstatus\tcluster_start0\tcluster_offset\n")
    for n, f in ASM:
        fa = Fasta(f, n, a.fai_dir); out = open(os.path.join(a.out, n + ".fa"), "w"); cl_all = []
        for ctg, cl in by[n].items():
            cid = {c["region"]: c for c in cl}
            for cs, ce, keys in clusters([(c["region"], int(c["interval_start"]), int(c["interval_end"])) for c in cl], a.pad, clen(fa, ctg)):
                first = min(keys, key=lambda g: FO[g])
                cl_all.append((FO[first][0], (ctg, cs), fa.fetch(ctg, cs, ce), (ctg, cs, ce, [cid[g] for g in keys])))
        nc = 0
        for (ctg, cs, ce, cells), name, off in concat(cl_all, out, n):
            for c in cells:
                nc += 1; ws, we = int(c["interval_start"]), int(c["interval_end"])
                # asm_start0 = assembly coordinate of panel-contig position 0 (assembly pos = asm_start0 + panel pos)
                win.write(f"{n}\t{c['region']}\t{name}\t{ctg}\t{cs - off}\t{ce}\t{ws}\t{we}\t{c['orientation']}\t{c['status']}\t{cs}\t{off}\n")
        out.close()
        subprocess.run(["samtools", "faidx", os.path.join(a.out, n + ".fa")], check=True)
        print(n, nc, "cells", file=sys.stderr)


def map_pos(x, B, mode):
    """Original-reference chrom position -> offset in the oriented haplotype window; (offset, exact)."""
    for b in B:
        if (b["rs"] <= x < b["re"]) or (mode == "end" and b["rs"] < x <= b["re"]): return hpos(b, x, mode), True
    prev = max((b for b in B if b["re"] <= x), key=lambda b: b["re"], default=None)
    nxt = min((b for b in B if b["rs"] >= x), key=lambda b: b["rs"], default=None)
    if prev and nxt:
        span_r = nxt["rs"] - prev["re"]
        return int(round(prev["he"] + (x - prev["re"]) * (nxt["hs"] - prev["he"]) / max(1, span_r))), False
    if prev: return prev["he"] + (x - prev["re"]), False
    return nxt["hs"] - (nxt["rs"] - x), False


def do_ref(a):
    ASM = read_assemblies(a.assemblies); names = [n for n, f in ASM]; fpath = dict(ASM)
    os.makedirs(a.out, exist_ok=True)
    regs = [l.rstrip("\n").split("\t") for l in open(a.bed)]
    GFF = read_gff(a.gff, {r[3] for r in regs})
    cells = {c["region"]: c for c in read_cells(a.cells) if c["assembly"] == a.target}
    ivs = collections.defaultdict(list)
    for l in open(a.intervals):
        x = l.rstrip("\n").split("\t")
        if x[1] == a.target: ivs[x[0]].append((int(x[3]) - 1, int(x[4])))
    fa = Fasta(fpath[a.target], a.target, a.fai_dir)
    mp = open(os.path.join(a.out, "map.tsv"), "w")
    mp.write("region\tlocated\tstatus\torientation\tasm_contig\tws\twe\tcluster\tcluster_orientation\treg_s\treg_e\tgene_s\tgene_e\t"
             "gene_start_exact\tgene_end_exact\tclean_e2e\tR0\n")
    U = {}                                      # usable genes: asm-coordinate features
    for chrom, s, e, g in (r[:4] for r in regs):
        R0, R1 = int(s), int(e); c = cells.get(g)
        if c is None or c["status"] not in LOCATED or c["contig"] in (".", "") or not c["blocks"]:
            mp.write(f"{g}\t0\t{c['status'] if c else 'absent'}" + "\t." * 14 + "\n"); continue
        ws, we = int(c["interval_start"]), int(c["interval_end"]); L = clen(fa, c["contig"]); o = c["orientation"]
        bl = [(int(b.split(":")[0]), int(b.split(":")[1]), b.split(":")[2]) for b in c["blocks"].split(";")]
        B = parse_blocks(bl, R0); W = we - ws
        lo, hi = -min(a.pad, ws if o == "+" else L - we), W + min(a.pad, L - we if o == "+" else ws)
        def iv_asm(x, y):
            """Original-reference [x, y) -> (asm [s, e), start exact, end exact) on the target's assembly contig."""
            qs, es = map_pos(x, B, "start"); qe, ee = map_pos(y, B, "end")
            qs = min(hi, max(lo, qs)); qe = min(hi, max(lo, qe))
            if qe <= qs: return None, es, ee
            if o == "+": return (ws + qs, ws + qe), es, ee
            return (we - qe, we - qs), es, ee
        gm = GFF[g]
        gi, gse, gee = iv_asm(gm["start0"], gm["end"]); ri, _, _ = iv_asm(R0, R1)
        iv = sorted(ivs.get(g, []))
        clean = int(any(x <= gm["start0"] and gm["end"] <= y for x, y in iv))
        gal = sum(max(0, min(y, gm["end"]) - max(x, gm["start0"])) for x, y in iv)
        if gal == 0 or gi is None:     # located window but no base of the gene span aligned: no usable target copy
            mp.write(f"{g}\t0\tno_aligned_gene_bp:{c['status']}" + "\t." * 14 + "\n"); continue
        ri = (min(ri[0], gi[0]), max(ri[1], gi[1])) if ri else gi
        feats = []
        for key, typ in (("utr5", "five_prime_UTR"), ("cds", "CDS"), ("utr3", "three_prime_UTR")):
            for x, y in gm[key]:
                fi, _, _ = iv_asm(x, y)
                if fi: feats.append((typ, fi))
        U[g] = dict(c=c, o=o, ws=ws, we=we, L=L, gi=gi, ri=ri, feats=feats, gse=gse, gee=gee, clean=clean, R0=R0, strand=gm["strand"])
    fo = open(os.path.join(a.out, a.ref_name + ".fa"), "w"); bed = open(os.path.join(a.out, "regions.bed"), "w")
    gff = open(os.path.join(a.out, "genes.gff"), "w"); gff.write("##gff-version 3\n")
    FO = {r[3]: (r[0], int(r[1])) for r in regs}
    byc = collections.defaultdict(list)
    for g, u in U.items(): byc[u["c"]["contig"]].append(g)
    cl_all = []
    for ctg, gl in byc.items():
        for cs, ce, keys in clusters([(g, U[g]["ws"], U[g]["we"]) for g in gl], a.pad, U[gl[0]]["L"]):
            ori = "+"                     # native strand, like the haplotype contigs (see the header)
            seq = fa.fetch(ctg, cs, ce)
            first = min(keys, key=lambda g: FO[g])
            cl_all.append((FO[first][0], (ctg, cs), seq, (ctg, cs, ce, ori, keys)))
    rows = {}; k = 0
    for (ctg, cs, ce, ori, keys), cname_full, off in concat(cl_all, fo, a.ref_name):
        k += 1; cname = cname_full[len(a.ref_name) + 1:]
        def tc(iv):
            x, y = iv
            return (x - cs + off, y - cs + off) if ori == "+" else (ce - y + off, ce - x + off)
        for g in keys:
            u = U[g]; flip = u["o"] != ori
            st = u["strand"] if not flip else {"+": "-", "-": "+"}.get(u["strand"], u["strand"])
            gs, ge = tc(u["gi"]); rs, re_ = tc(u["ri"])
            rows[g] = (cname, rs, re_)
            gff.write(f"{cname}\ttarget2\tgene\t{gs + 1}\t{ge}\t.\t{st}\t.\tID={g}\n")
            gff.write(f"{cname}\ttarget2\tmRNA\t{gs + 1}\t{ge}\t.\t{st}\t.\tID={g}.t1;Parent={g}\n")
            for typ, fi in u["feats"]:
                x, y = tc(fi); gff.write(f"{cname}\ttarget2\t{typ}\t{x + 1}\t{y}\t.\t{st}\t.\tParent={g}.t1\n")
            mp.write(f"{g}\t1\t{u['c']['status']}\t{u['o']}\t{ctg}\t{u['ws']}\t{u['we']}\t{cname}:{off}\t{ori}\t{rs}\t{re_}\t{gs}\t{ge}\t"
                     f"{int(u['gse'])}\t{int(u['gee'])}\t{u['clean']}\t{u['R0']}\n")
    for chrom, s, e, g in (r[:4] for r in regs):    # regions in the original order
        if g in rows: bed.write("%s\t%d\t%d\t%s\n" % (rows[g] + (g,)))
    fo.close(); bed.close(); gff.close()
    subprocess.run(["samtools", "faidx", os.path.join(a.out, a.ref_name + ".fa")], check=True)
    with open(os.path.join(a.out, "assemblies.tsv"), "w") as asm:
        asm.write(f"{a.ref_name}\t{os.path.join(a.out, a.ref_name + '.fa')}\n")
        for n in names: asm.write(f"{n}\t{os.path.abspath(os.path.join(a.haps, n + '.fa'))}\n")
    print(f"target {a.target}: {len(U)} of {len(regs)} regions located, {k} clusters", file=sys.stderr)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("haps", "ref"))
    for x in ("cells", "assemblies", "fai-dir", "out"): ap.add_argument("--" + x, required=True)
    for x in ("intervals", "bed", "gff", "target", "haps"): ap.add_argument("--" + x, default="")
    ap.add_argument("--pad", type=int, default=10000); ap.add_argument("--ref-name", default="TGT")
    a = ap.parse_args()
    do_haps(a) if a.mode == "haps" else do_ref(a)
