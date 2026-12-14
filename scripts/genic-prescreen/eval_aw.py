#!/usr/bin/env python
"""Validation of genic_prescreen.py against AnchorWave for one line.

Truth = runs of AnchorWave SNPs inside genes (same genic definition as the prescreen run), four definitions:
  d10in100  >= 10 SNPs within 100 bp      d5in10  >= 5 within 10 bp      d8in20  >= 8 within 20 bp
  consec    maximal runs of SNPs with <= 2 non-SNP bases between neighbours and >= 5 SNPs
A run's span is [first SNP, last SNP] of the merged dense windows; its genic SNPs are those inside the genic space.

Writes OUT.runs.tsv (one row per run and definition), OUT.intervals_aw.tsv (per prescreen interval: AnchorWave SNPs and
runs inside it), OUT.genes_aw.tsv (per gene run counts), OUT.snps_bg.json (Ts/Tv and block identity of genic AnchorWave
SNPs outside any run, by definition).

usage: eval_aw.py --aw-gvcf AW.g.vcf.gz --prescreen PREFIX --gff GFF --out-prefix OUT [--genic gene|cds|flank ...]
"""
import argparse, gzip, json, sys, time
import numpy as np
from genic_prescreen import (Space, parse_gff, genic_regions, query, dense_windows, consecutive_runs, merge,
                             max_in_window, longest_consecutive, TS)

DEFS = [("d10in100", "w", 10, 100), ("d5in10", "w", 5, 10), ("d8in20", "w", 8, 20), ("consec", "c", 2, 5)]
ICLS = ["snp_cluster", "inverted_aligned", "unaligned", "deletion", "replacement_other", "replacement_similar_length"]


def aw_records(bcftools, gvcf, chrom, reg, pad):
    """AnchorWave SNPs (pos, ref, alt, block id) and gap-free blocks (start, end, n_snp) on + strand."""
    fmt = r"%POS\t%REF\t%ALT{0}\t%INFO/END\t%INFO/ASM_Chr\t%INFO/ASM_Start\t%INFO/ASM_End\t%INFO/ASM_Strand\n"
    sp_, sr, sa, sb = [], [], [], []
    blocks = []; cur = None
    for p, r, a, e, ac, as_, ae, st in query(bcftools, gvcf, chrom, reg, fmt, pad):
        p = int(p)
        if a in (".", "*") or as_ == "." or (a != "<NON_REF>" and len(r) != len(a)):
            if cur: blocks.append(cur)
            cur = None; continue
        end = int(e) if e != "." else p
        as_, ae = int(as_), int(ae)
        lo = min(as_, ae)
        snp = a != "<NON_REF>" and len(r) == 1
        hi = max(as_, ae)
        if cur and cur[3] == ac and cur[5] == st and p == cur[1] + 1 and \
                ((st != "-" and lo == cur[6] + 1) or (st == "-" and hi == cur[4] - 1)):
            cur[1] = end; cur[2] += snp; cur[4] = lo; cur[6] = max(as_, ae)
        else:
            if cur: blocks.append(cur)
            cur = [p, end, int(snp), ac, lo, st, max(as_, ae)]
        if snp:
            sp_.append(p); sr.append(r.upper()); sa.append(a.upper()); sb.append(len(blocks))
    if cur: blocks.append(cur)
    return (np.array(sp_, np.int64), np.array(sr), np.array(sa), np.array(sb, np.int64),
            np.array([[b[0], b[1], b[2]] for b in blocks], np.int64).reshape(-1, 3))


def read_intervals(path):
    rows = []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for l in fh:
            rows.append(dict(zip(hdr, l.rstrip("\n").split("\t"))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aw-gvcf", required=True)
    ap.add_argument("--prescreen", required=True, help="prescreen output prefix (PREFIX.intervals.tsv, PREFIX.pred_snps.tsv.gz)")
    ap.add_argument("--gff", help="optional; without it truth runs and metrics are genome-wide")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--genic", default="gene"); ap.add_argument("--flank", type=int, default=1000)
    ap.add_argument("--biotypes", default="protein_coding")
    ap.add_argument("--chroms", default=",".join(f"chr{i}" for i in range(1, 11)))
    ap.add_argument("--pad", type=int, default=5000, help="bp around genic regions read from the AnchorWave gVCF")
    ap.add_argument("--bcftools", default="bcftools")
    a = ap.parse_args()
    t0 = time.time()
    chroms = a.chroms.split(",")
    if a.gff:
        genes, gcds, gexon = parse_gff(a.gff, None if a.biotypes == "all" else set(a.biotypes.split(",")), set(chroms))
        per_gene, regions = genic_regions(genes, gcds, a.genic, a.flank)
    else:
        import re, subprocess
        genes, gcds, gexon, per_gene = {}, {}, {}, {}
        hdr = subprocess.run([a.bcftools, "view", "-h", a.aw_gvcf], capture_output=True, text=True, check=True).stdout
        clen = {m.group(1): int(m.group(2)) for m in re.finditer(r"##contig=<ID=([^,>]+),length=(\d+)", hdr)}
        regions = {c: [[1, clen[c]]] for c in chroms if c in clen}
        a.genic = "genome"
    ivs = read_intervals(a.prescreen + ".intervals.tsv")
    pred = {}
    with gzip.open(a.prescreen + ".pred_snps.tsv.gz", "rt") as fh:
        fh.readline()
        for l in fh:
            c, p, i = l.rstrip("\n").split("\t")
            pred.setdefault(i, []).append(int(p))
    fr = open(a.out_prefix + ".runs.tsv", "w")
    fr.write("definition\tchrom\tstart\tend\tn_snps\tn_genic_snps\tgenes\tcds_snps\tutr_snps\tintron_snps\tflank_snps\tts\ttv\t"
             "block_bp\tblock_identity\tlongest_consecutive\tasmqc_state\tprimary_interval\tprimary_class\tfrac_snps_in_primary\t"
             "frac_snps_flagged\n")
    fi = open(a.out_prefix + ".intervals_aw.tsv", "w")
    fi.write("interval_id\tclass\taw_genic_snps\t" + "\t".join(f"aw_{d}_snps" for d, *_ in DEFS) +
             "\taw_event_snps\taw_event_longest_run\taw_event_max_in_10bp\taw_event_max_in_20bp\taw_event_max_in_100bp\t"
             "aw_event_covered_bp\tpred_snps_same_pos\n")
    fg = open(a.out_prefix + ".genes_aw.tsv", "w")
    fg.write("gene_id\tchrom\tgenic_bp\taw_genic_snps\t" + "\t".join(f"runs_{d}\tsnps_{d}" for d, *_ in DEFS) + "\n")
    bg = {d: dict(ts=0, tv=0, n=0) for d, *_ in DEFS}; bg["all"] = dict(ts=0, tv=0, n=0)
    bg_blk = {d: [] for d, *_ in DEFS}
    nsum = dict(genic_bp=0, aw_genic_snps=0)
    for chrom in chroms:
        reg = regions.get(chrom, [])
        if not reg:
            continue
        sp = Space(reg)
        ann = np.zeros(sp.n, np.uint8)   # 1 flank 2 intron 3 UTR 4 CDS
        cg = [g for g in per_gene if genes[g]["chrom"] == chrom]
        for g in cg:
            d = genes[g]
            if a.genic == "flank":
                sp.paint(ann, max(1, d["start"] - a.flank), d["end"] + a.flank, 1)
        for g in cg:
            d = genes[g]
            for i0, i1 in sp.spans(d["start"], d["end"]): ann[i0:i1] = np.maximum(ann[i0:i1], 2)
            for s, e in gexon.get(g, []):
                for i0, i1 in sp.spans(s, e): ann[i0:i1] = np.maximum(ann[i0:i1], 3)
            for s, e in gcds.get(g, []):
                for i0, i1 in sp.spans(s, e): ann[i0:i1] = 4
        if a.genic == "cds":
            ann[:] = 4
        # prescreen interval id per genic base (exclusive classes paint over clusters)
        civ = [r for r in ivs if r["chrom"] == chrom]
        owner = np.full(sp.n, -1, np.int32)
        pri = {c: i for i, c in enumerate(ICLS)}
        for k in sorted(range(len(civ)), key=lambda k: pri.get(civ[k]["class"], -1)):
            if civ[k]["class"] in pri:
                sp.paint(owner, int(civ[k]["start"]) + 1, int(civ[k]["end"]), k)
        pos, ref, alt, blk, blocks = aw_records(a.bcftools, a.aw_gvcf, chrom, reg, a.pad)
        gi = sp.idx(pos)
        gen = gi >= 0
        ts = np.array([(x, y) in TS for x, y in zip(ref, alt)], bool)
        blen = blocks[blk, 1] - blocks[blk, 0] + 1 if blocks.size else np.zeros(0, np.int64)
        bid = 1 - blocks[blk, 2] / np.maximum(1, blen) if blocks.size else np.zeros(0)
        nsum["genic_bp"] += sp.n; nsum["aw_genic_snps"] += int(gen.sum())
        bg["all"]["n"] += int(gen.sum()); bg["all"]["ts"] += int((gen & ts).sum()); bg["all"]["tv"] += int((gen & ~ts).sum())
        gS = sorted((min(s for s, _ in per_gene[g]), max(e for _, e in per_gene[g]), g) for g in cg)
        gSa = np.array([x[0] for x in gS]); gEa = np.array([x[1] for x in gS]); gEm = np.maximum.accumulate(gEa)

        def genes_over(s, e):
            j = int(np.searchsorted(gSa, e, "right")); i = int(np.searchsorted(gEm, s, "left"))
            return [gS[k][2] for k in range(i, j) if gEa[k] >= s]
        gene_runs = {g: {d: [0, 0] for d, *_ in DEFS} for g in cg}
        insnp_k = {}
        for dname, kind, k, w in DEFS:
            runs = dense_windows(pos, k, w) if kind == "w" else consecutive_runs(pos, k, w)
            inrun = np.zeros(pos.size, bool)
            for s, e in runs:
                i0, i1 = np.searchsorted(pos, s, "left"), np.searchsorted(pos, e, "right")
                sel = np.arange(i0, i1)
                g_sel = sel[gen[sel]]
                if g_sel.size == 0:
                    continue
                inrun[sel] = True
                o = owner[gi[g_sel]]
                fl = o >= 0
                if fl.any():
                    vals, cnt = np.unique(o[fl], return_counts=True)
                    prim = int(vals[cnt.argmax()]); pf = cnt.max() / g_sel.size
                    pid, pcls = civ[prim]["interval_id"], civ[prim]["class"]
                else:
                    pid, pcls, pf = ".", ".", 0.0
                cls_present = sorted({civ[x]["class"] for x in o[fl]}) if fl.any() else []
                an = ann[gi[g_sel]]
                mid = g_sel[g_sel.size // 2]
                gl = genes_over(s, e)
                for g in gl:
                    if g in gene_runs:
                        gene_runs[g][dname][0] += 1
                fr.write(f"{dname}\t{chrom}\t{s - 1}\t{e}\t{sel.size}\t{g_sel.size}\t{','.join(gl) or '.'}\t"
                         f"{int((an == 4).sum())}\t{int((an == 3).sum())}\t{int((an == 2).sum())}\t{int((an == 1).sum())}\t"
                         f"{int(ts[g_sel].sum())}\t{int((~ts[g_sel]).sum())}\t{int(blen[mid])}\t{bid[mid]:.4f}\t"
                         f"{longest_consecutive(pos[sel], 2)}\t{','.join(cls_present) or 'aligned_not_flagged'}\t{pid}\t{pcls}\t"
                         f"{pf:.3f}\t{fl.mean():.3f}\n")
            insnp_k[dname] = inrun
            m = gen & ~inrun
            bg[dname]["n"] += int(m.sum()); bg[dname]["ts"] += int((m & ts).sum()); bg[dname]["tv"] += int((m & ~ts).sum())
            if m.any():
                bg_blk[dname].append(np.stack([blen[m], bid[m]], 1))
        # per-gene snp counts in runs
        gidx = {g: [x for s, e in per_gene[g] for x in sp.spans(s, e)] for g in cg}
        gsn = gi[gen]
        order = np.argsort(gsn); gsn_s = gsn[order]
        flags_s = {d: insnp_k[d][gen][order] for d in insnp_k}
        for g in cg:
            sel = np.concatenate([np.arange(np.searchsorted(gsn_s, i0), np.searchsorted(gsn_s, i1)) for i0, i1 in gidx[g]]) \
                if gidx[g] else np.zeros(0, np.int64)
            L = sum(i1 - i0 for i0, i1 in gidx[g])
            fg.write(f"{g}\t{chrom}\t{L}\t{sel.size}\t" + "\t".join(
                f"{gene_runs[g][d][0]}\t{int(flags_s[d][sel].sum())}" for d, *_ in DEFS) + "\n")
        # per prescreen interval
        for r in civ:
            s, e = int(r["start"]) + 1, int(r["end"])
            i0, i1 = np.searchsorted(pos, s, "left"), np.searchsorted(pos, e, "right")
            sel = np.arange(i0, i1); gsel = sel[gen[sel]]
            ev = pos[sel]
            covered = sum(i1_ - i0_ for i0_, i1_ in sp.spans(max(1, s), e)) if e - s < 200000 else -1
            pp = pred.get(r["interval_id"], [])
            same = len(set(pp) & set(ev.tolist())) if pp else 0
            fi.write(f"{r['interval_id']}\t{r['class']}\t{gsel.size}\t" +
                     "\t".join(str(int(insnp_k[d][gsel].sum())) for d, *_ in DEFS) +
                     f"\t{ev.size}\t{longest_consecutive(ev, 2)}\t{max_in_window(ev, 10)}\t{max_in_window(ev, 20)}\t"
                     f"{max_in_window(ev, 100)}\t{covered}\t{same}\n")
        print(f"[{time.time() - t0:.0f}s] {chrom}: {int(gen.sum())} genic AW SNPs, {blocks.shape[0]} blocks", file=sys.stderr)
    out = dict(nsum, background={d: dict(v, ts_tv=v["ts"] / max(1, v["tv"])) for d, v in bg.items()})
    for d, L in bg_blk.items():
        if L:
            x = np.concatenate(L)
            out["background"][d]["frac_in_blocks_lt300"] = float((x[:, 0] < 300).mean())
            out["background"][d]["median_block_identity"] = float(np.median(x[:, 1]))
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(a.out_prefix + ".snps_bg.json", "w"), indent=1)


if __name__ == "__main__":
    main()
