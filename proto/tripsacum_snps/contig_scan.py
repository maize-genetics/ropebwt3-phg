#!/usr/bin/env python3
"""Alignment contiguity across each gene span, per gene x non-reference haplotype, from unit-level regsnp pickles.

    contig_scan.py --pkl-dir $O/r7/genes/upkl/genes --genes-bed $O/genes_all/genes.bed --gff GFF \
        --assemblies assemblies_fasta.tsv --fai-dir $O/fai --out-dir $O/r10_contig --workers 14

Writes cells.tsv (one row per gene x haplotype with any alignment block or interval in the unit) and breaks.tsv (one row
per maximal unaligned stretch of the gene span between / outside aligned intervals, for cells with >= 1 aligned base in
the gene span). Gene span = GFF gene feature on Florida a; CDS / UTR / intron from its first mRNA (common.read_gff).

Break kind, from the pickle fields (= regsnp intervals.tsv and cells.tsv 'blocks'), by priority over the pieces of a break:
  alignment_end    part of the break lies before the cell's first / after its last alignment block (the anchor chain or
                   fallback chain does not reach); contig_end when the haplotype window touches its contig end on that side
  N_gap_hap        between two blocks (regsnp op U/V: piece not aligned) and the haplotype sequence between them has N
  unaligned_gap    between two blocks, no N: a too-big piece left unaligned (regsnp 'too_big')
  N_ref / N_hap    inside a block, the reference / haplotype bases there contain N
  masked           inside a block, >= 50 bp, no N: diverged-block mask (with any dropped-call span next to it);
                   50 bp is masked_blocks.py's first choice
  short_drop       inside a block, < 50 bp, no N: span of a dropped call (touching masked/N) or a short masked gap
Location priority CDS > UTR > intron > other (inside the gene, outside its first mRNA's exons and introns).
"""
import argparse, collections, gzip, os, pickle, sys
from multiprocessing import Pool
# (common.py and contig_common.py sit beside this script)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, read_gff, read_assemblies
from contig_common import parse_blocks, hap_over, merge, subtract, ovl

ap = argparse.ArgumentParser()
for x in ("pkl-dir", "genes-bed", "gff", "assemblies", "fai-dir", "out-dir"): ap.add_argument("--" + x, required=True)
ap.add_argument("--workers", type=int, default=14); ap.add_argument("--limit", type=int, default=0)
a = ap.parse_args()

GB = [l.rstrip("\n").split("\t") for l in open(a.genes_bed)]
GFF = read_gff(a.gff, {r[3] for r in GB})
by_unit = collections.defaultdict(list)
for c, s, e, g, u in GB: by_unit[u].append(g)
CLEN = {}
for n, f in read_assemblies(a.assemblies):
    fai = f + ".fai" if os.path.exists(f + ".fai") else os.path.join(a.fai_dir, n + ".fai")
    for l in open(fai):
        x = l.split("\t"); CLEN[(n, x[0])] = int(x[1])


def loc_of(gm, s, e):
    cds = ovl(gm["cds"], s, e); utr = ovl(gm["utr5"] + gm["utr3"], s, e); intr = ovl(gm["introns"], s, e)
    oth = (e - s) - cds - utr - intr
    lab = "CDS" if cds else "UTR" if utr else "intron" if intr else "other"
    return lab, cds, utr, intr, oth


def work(u):
    d = pickle.load(gzip.open(os.path.join(a.pkl_dir, u + ".pkl.gz"))); R0 = d["R0"]; ref = d["ref"]
    cells, brk = [], []
    for g in by_unit[u]:
        gm = GFF[g]; gs, ge = gm["start0"], gm["end"]; glen = ge - gs
        cds_len = sum(e - s for s, e in gm["cds"])
        for n, h in d["haps"].items():
            if n == REF: continue
            iv = merge([(max(s, gs), min(e, ge)) for s, e in h["intervals"] if min(e, ge) > max(s, gs)])
            B = parse_blocks(h["blocks"], R0) if h["blocks"] else []
            if not iv and not B: continue
            alg = sum(e - s for s, e in iv)
            e2e = int(len(iv) == 1 and iv[0] == (gs, ge))
            longest = max((e - s for s, e in iv), default=0)
            cds_al = sum(ovl(iv, s, e) for s, e in gm["cds"])
            nb = 0
            if iv:
                # breaks classified on the full unaligned stretch in the unit (it may run past the gene ends);
                # length and location reported for the part inside the gene span
                gaps = [(x, y) for x, y in subtract([(d["R0"], d["R1"])], merge(h["intervals"])) if x < ge and y > gs]
                for bs, be in gaps:
                    pieces = []
                    bcov = [(b["rs"], b["re"]) for b in B]
                    inb = []
                    for b in B:
                        x, y = max(bs, b["rs"]), min(be, b["re"])
                        if x < y: inb.append((x, y, b))
                    outb = subtract([(bs, be)], sorted((x, y) for x, y, _ in inb))
                    kinds = set()
                    first = min((b["rs"] for b in B), default=None); last = max((b["re"] for b in B), default=None)
                    for x, y in outb:
                        if first is None or y <= first or x >= last:
                            left = first is None or y <= first
                            # haplotype side of this end: window start for '+' and left, etc.
                            ws, we, ctg = h.get("ws"), h.get("we"), h.get("contig")
                            ce = False
                            try:
                                ws, we = int(ws), int(we); L = CLEN.get((n, ctg)) or CLEN.get((n, n + "_" + ctg))
                                plus = h.get("strand", "+") == "+"
                                at_start = (left and plus) or (not left and not plus)
                                ce = (ws <= 0) if at_start else (L is not None and we >= L)
                            except (TypeError, ValueError): pass
                            kinds.add("contig_end" if ce else "alignment_end")
                        else:
                            pb = max((b for b in B if b["re"] <= x), key=lambda b: b["re"], default=None)
                            nbk = min((b for b in B if b["rs"] >= y), key=lambda b: b["rs"], default=None)
                            hs = h["hapseq"][min(pb["he"], nbk["hs"]):max(pb["he"], nbk["hs"])] if pb and nbk else ""
                            kinds.add("N_gap_hap" if "N" in hs.upper() else "unaligned_gap")
                    for x, y, b in inb:
                        if "N" in ref[x - R0:y - R0].upper(): kinds.add("N_ref")
                        elif "N" in hap_over(b, h["hapseq"], x, y).upper(): kinds.add("N_hap")
                        elif y - x >= 50: kinds.add("masked")
                        else: kinds.add("short_drop")
                    for k in ("contig_end", "alignment_end", "N_gap_hap", "unaligned_gap", "N_ref", "N_hap", "masked", "short_drop"):
                        if k in kinds: kind = k; break
                    cs_, ce_ = max(bs, gs), min(be, ge)
                    lab, c_, u_, i_, o_ = loc_of(gm, cs_, ce_)
                    brk.append((g, n, cs_, ce_, ce_ - cs_, be - bs, kind, "+".join(sorted(kinds)), lab, c_, u_, i_, o_, int(bs <= gs or be >= ge)))
                    nb += 1
            cells.append((g, u, n, h["status"], glen, len(iv), alg, round(alg / glen, 5), e2e, round(longest / glen, 5), cds_len, cds_al, nb, len(B)))
    return cells, brk


if __name__ == "__main__":
    os.makedirs(a.out_dir, exist_ok=True)
    units = list(by_unit)
    if a.limit: units = units[:a.limit]
    fc = open(os.path.join(a.out_dir, "cells.tsv"), "w"); fb = open(os.path.join(a.out_dir, "breaks.tsv"), "w")
    fc.write("gene\tunit\thap\tstatus\tgene_len\tn_intervals\taligned_bp\taligned_share\tend_to_end\tlongest_share\tcds_len\tcds_aligned_bp\tn_breaks\tn_blocks_unit\n")
    fb.write("gene\thap\tstart0\tend\tlen\tfull_len\tkind\tkinds_all\tlocation\tcds_bp\tutr_bp\tintron_bp\tother_bp\tat_gene_end\n")
    with Pool(a.workers) as p:
        for cells, brk in p.imap(work, units, chunksize=8):
            for r in cells: fc.write("\t".join(map(str, r)) + "\n")
            for r in brk: fb.write("\t".join(map(str, r)) + "\n")
    fc.close(); fb.close()
