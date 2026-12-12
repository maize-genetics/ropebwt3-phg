#!/usr/bin/env python3
"""Second alignment target trial: contiguity under two targets, and calls carried back to the original reference.

    target2_compare.py --panel PANEL_DIR --haps HAPDIR --orig-contig V2_CONTIG_DIR --ctrl-contig CTRL_CONTIG_DIR \
        --t2-contig T2_CONTIG_DIR --orig-pkl V2_RUN/genes --t2-pkl T2_RUN/genes --target NAME --out-dir DIR

PANEL_DIR = target2_panel.py ref output for the second target (map.tsv); HAPDIR = target2_panel.py haps output
(windows.tsv). Contig dirs hold contig_scan.py cells.tsv (orig = the v2 run against the original reference; ctrl = the
small panel with the original reference as target, a check that the panel construction is neutral; t2 = the small panel
with the second target).

Writes in DIR:
  cells_by_hap.tsv   per haplotype x run: cells, end to end, whole CDS, aligned share (genes with a usable target copy;
                     cells = haplotype has a located copy in the original run; a cell with nothing aligned counts as
                     not end to end / not whole CDS / 0 aligned bp)
  cells_by_group.tsv the same by group, plus 'nearer' = each haplotype on its own group's target
  missing_target.tsv original-run values on the genes without a usable target copy
  carry_back.tsv     second-target calls by class: Florida position / in sequence Florida lacks (anchored) / none
  agreement.tsv      per haplotype group: sites callable both ways, base agreement, gain / loss cells
Groups (as in the task): south = Florida a/b, C062-T156, C070-T158, C009-T009, six T007 copies; north = the 13 full
northern haplotypes; T066p = the three partial gametes. The two targets themselves are left out of group values.
"""
import argparse, collections, csv, gzip, os, pickle, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import span
from contig_common import parse_blocks

FL = "Td-FL-9056069-6-REFERENCE-PanAnd-2.0a"
SOUTH = [FL, "Td-FL-9056069-6-REFERENCE-PanAnd-2.0b", "Td-C062-T156", "C070-T158", "C009-T009", "T007p-copy1", "T007p-copy2",
         "C011-T007", "C023-T007", "C027-T007", "C050-T007"]
NORTH = ["Td-C062-T020", "Td-Pete2-hap1", "Td-Pete2-hap2", "C009-T086", "C011-T055", "C023-unknown", "C027-T065", "C050-T102",
         "C070-T020", "C076-T020", "C076-T198", "C081-T093", "C081-T199"]
T066 = ["T066p-gC030", "T066p-gC031", "T066p-gC032"]

ap = argparse.ArgumentParser()
for x in ("panel", "haps", "orig-contig", "ctrl-contig", "t2-contig", "orig-pkl", "t2-pkl", "target", "out-dir"):
    ap.add_argument("--" + x, required=True)
a = ap.parse_args()
TG = a.target
os.makedirs(a.out_dir, exist_ok=True)
group = {**{n: "south" for n in SOUTH}, **{n: "north" for n in NORTH}, **{n: "T066p" for n in T066}}

MAP = {r["region"]: r for r in csv.DictReader(open(os.path.join(a.panel, "map.tsv")), delimiter="\t")}
usable = [g for g, r in MAP.items() if r["located"] == "1"]; missing = [g for g, r in MAP.items() if r["located"] != "1"]
WIN = {(r["hap"], r["region"]): r for r in csv.DictReader(open(os.path.join(a.haps, "windows.tsv")), delimiter="\t")}


def load_cells(d):
    out = {}
    for r in csv.DictReader(open(os.path.join(d, "cells.tsv")), delimiter="\t"):
        out[(r["gene"], r["hap"])] = r
    return out


RUNS = {"florida": load_cells(a.orig_contig), "control": load_cells(a.ctrl_contig), "target2": load_cells(a.t2_contig)}
haps = SOUTH + NORTH + T066


# gene length per run (for cells with no row, aligned share denominator)
GLEN = {run: {} for run in RUNS}
for run, C in RUNS.items():
    for (g, h), r in C.items(): GLEN[run][g] = int(r["gene_len"])
GCDS = {run: {} for run in RUNS}
for run, C in RUNS.items():
    for (g, h), r in C.items(): GCDS[run][g] = int(r["cds_len"])


def stats(run, genes, hs):
    n = e2e = cw = ncds = 0; al = gl = 0; C = RUNS[run]
    for g in genes:
        for h in hs:
            if (h, g) not in WIN: continue
            if (run == "florida" and h == FL) or (run == "target2" and h == TG): continue
            r = C.get((g, h)); n += 1
            L = GLEN[run].get(g, 0); gl += L
            cl = GCDS[run].get(g, 0); ncds += cl > 0
            if r is None: continue
            e2e += r["end_to_end"] == "1"; al += int(r["aligned_bp"])
            if cl > 0: cw += r["cds_aligned_bp"] == r["cds_len"]
    return dict(cells=n, end_to_end=e2e / max(1, n), cds_whole=cw / max(1, ncds), aligned_share=al / max(1, gl))


with open(os.path.join(a.out_dir, "cells_by_hap.tsv"), "w") as f:
    f.write("hap\tgroup\trun\tcells\tend_to_end\tcds_whole\taligned_share\n")
    for h in haps:
        for run in RUNS:
            s = stats(run, usable, [h])
            if s["cells"] == 0: continue
            f.write(f"{h}\t{group[h]}\t{run}\t{s['cells']}\t{s['end_to_end']:.4f}\t{s['cds_whole']:.4f}\t{s['aligned_share']:.4f}\n")
G = {"south": [h for h in SOUTH if h != FL], "north": [h for h in NORTH if h != TG], "T066p": T066}
with open(os.path.join(a.out_dir, "cells_by_group.tsv"), "w") as f:
    f.write("group\trun\tcells\tend_to_end\tcds_whole\taligned_share\n")
    for gname, hs in G.items():
        for run in RUNS:
            s = stats(run, usable, hs)
            f.write(f"{gname}\t{run}\t{s['cells']}\t{s['end_to_end']:.4f}\t{s['cds_whole']:.4f}\t{s['aligned_share']:.4f}\n")
    # nearer target: south on the original reference, north on the second target (T066p gametes are northern? left out)
    agg = collections.Counter()
    for run, hs in (("florida", G["south"]), ("target2", G["north"])):
        s = stats(run, usable, hs)
        agg["cells"] += s["cells"]; agg["e2e"] += s["end_to_end"] * s["cells"]
    for run, hs in (("florida", G["south"] + G["north"]), ("target2", G["south"] + G["north"])):
        s = stats(run, usable, hs)
        f.write(f"south+north\t{run}\t{s['cells']}\t{s['end_to_end']:.4f}\t{s['cds_whole']:.4f}\t{s['aligned_share']:.4f}\n")
    f.write(f"south+north\tnearer\t{agg['cells']}\t{agg['e2e'] / max(1, agg['cells']):.4f}\t.\t.\n")
with open(os.path.join(a.out_dir, "missing_target.tsv"), "w") as f:
    f.write(f"# {len(missing)} genes without a usable {TG} copy; original-reference (florida) values on them\n")
    f.write("group\tcells\tend_to_end\tcds_whole\taligned_share\n")
    for gname, hs in G.items():
        s = stats("florida", missing, hs)
        f.write(f"{gname}\t{s['cells']}\t{s['end_to_end']:.4f}\t{s['cds_whole']:.4f}\t{s['aligned_share']:.4f}\n")


# ---------------------------------------------------------------- carry calls back to the original reference
def load(d, g):
    return pickle.load(gzip.open(os.path.join(d, g + ".pkl.gz")))


def hap_arrays(d, h):
    """(covered bool array, base array) over the region of pickle d for haplotype h; '-' inside its deletions."""
    R0 = d["R0"]; L = d["R1"] - R0; cov = np.zeros(L, bool); base = np.frombuffer(d["ref"].encode(), dtype="S1").copy()
    rec = d["haps"].get(h)
    if rec is None: return cov, base
    for s, e in rec["intervals"]: cov[max(0, s - R0):max(0, min(L, e - R0))] = True
    for v in rec["variants"]:
        k, s, e = span(v)
        if k == "S": base[s - R0] = v[2][0].encode()
        elif k == "D": base[max(0, s - R0):min(L, e - R0)] = b"-"
    return cov, base


cls_n = collections.Counter(); cls_sites = collections.defaultdict(set)
agr = collections.Counter()
for g in usable:
    d1 = load(a.orig_pkl, g); d2 = load(a.t2_pkl, g)
    R0t, R1t = d2["R0"], d2["R1"]; Lt = R1t - R0t; R0f, R1f = d1["R0"], d1["R1"]
    fh = d2["haps"].get(FL)
    tmap = np.full(Lt, -1, np.int64)        # target region offset -> Florida chrom position (aligned =/X columns)
    lack = np.zeros(Lt, bool)               # target bases Florida a lacks (D in Florida's alignment to the target)
    anchor = np.full(Lt, -1, np.int64)
    if fh and fh["blocks"]:
        w = WIN[(FL, g)]; S = int(w["asm_start0"]); ws, we = int(fh["ws"]), int(fh["we"]); plus = fh["strand"] == "+"
        fpos = (lambda q: S + ws + q) if plus else (lambda q: S + we - 1 - q)
        fiv = np.zeros(Lt, bool)
        for s, e in fh["intervals"]: fiv[s - R0t:e - R0t] = True
        for b in parse_blocks(fh["blocks"], R0t):
            r, q = b["rs"], b["hs"]
            for n, op in b["ops"]:
                if op in "=XM":
                    for i in range(n):
                        if fiv[r - R0t + i]: tmap[r - R0t + i] = fpos(q + i)
                    r += n; q += n
                elif op == "D":
                    for i in range(n):
                        if fiv[r - R0t + i]: lack[r - R0t + i] = True; anchor[r - R0t + i] = fpos(q - 1)
                    r += n
                else: q += n
    # calls of the second-target run, classed by where their span lands
    for h, rec in d2["haps"].items():
        if h in ("TGT", TG, FL) or h not in group: continue
        for v in rec["variants"]:
            k, s, e = span(v)
            pos = [v[0] - R0t] if k != "D" else [v[0] - R0t] + list(range(s - R0t, e - R0t))
            if k == "I": pos = [v[0] - R0t, min(Lt - 1, v[0] - R0t + 1)]
            pos = [p for p in pos if 0 <= p < Lt]
            if pos and all(tmap[p] >= 0 for p in pos): c = "florida_position"
            elif pos and all(tmap[p] >= 0 or lack[p] for p in pos): c = "in_florida_lacking_seq_anchored"
            else: c = "no_florida_position"
            cls_n[(group[h], c)] += 1; cls_sites[c].add((g, v[0], v[1], v[2]))
    # base agreement at mapped columns, gain / loss of callable cells
    ok = tmap >= 0
    inreg = ok & (tmap >= R0f) & (tmap < R1f)
    cols_t = np.nonzero(inreg)[0]; cols_f = tmap[cols_t] - R0f
    tbase = np.frombuffer(d2["ref"].encode(), dtype="S1"); fbase = np.frombuffer(d1["ref"].encode(), dtype="S1")
    A1 = {}; A2 = {}
    hs = [h for h in group if h not in (FL, TG)]
    for h in hs: A1[h] = hap_arrays(d1, h); A2[h] = hap_arrays(d2, h)
    if fh and fh.get("strand") == "-":      # target copy on the other strand: Florida-side bases complemented
        comp = lambda x: np.frombuffer(x.tobytes().translate(bytes.maketrans(b"ACGTN", b"TGCAN")), dtype="S1")
        fbase = comp(fbase); A1 = {h: (c, comp(b)) for h, (c, b) in A1.items()}
    agr[("all", "minus_strand_genes")] += int(bool(fh and fh.get("strand") == "-"))
    var = tbase[cols_t] != fbase[cols_f]
    for h in hs:
        var |= (A1[h][1][cols_f] != fbase[cols_f]) & A1[h][0][cols_f]
        var |= (A2[h][1][cols_t] != tbase[cols_t]) & A2[h][0][cols_t]
    for h in hs:
        c1, b1 = A1[h]; c2, b2 = A2[h]; gr = group[h]
        x1 = c1[cols_f]; x2 = c2[cols_t]; y1 = b1[cols_f]; y2 = b2[cols_t]
        both = x1 & x2
        agr[(gr, "columns")] += len(cols_t)
        agr[(gr, "both_callable_cells")] += int(both.sum())
        agr[(gr, "var_site_both_cells")] += int((both & var).sum())
        agr[(gr, "var_site_agree")] += int((both & var & (y1 == y2)).sum())
        agr[(gr, "all_agree")] += int((both & (y1 == y2)).sum())
        agr[(gr, "gain_cells")] += int((x2 & ~x1).sum())
        agr[(gr, "gain_cells_nonFlorida_base")] += int((x2 & ~x1 & (y2 != fbase[cols_f])).sum())
        agr[(gr, "loss_cells")] += int((x1 & ~x2).sum())
        agr[(gr, "var_site_gain_cells")] += int((x2 & ~x1 & var).sum())
        agr[(gr, "lacking_seq_callable_cells")] += int((c2 & lack).sum())
    agr[("all", "mapped_target_columns")] += int(ok.sum()); agr[("all", "target_region_columns")] += Lt
    agr[("all", "mapped_in_florida_region")] += len(cols_t); agr[("all", "lacking_columns")] += int(lack.sum())
    agr[("all", "var_columns")] += int(var.sum())

with open(os.path.join(a.out_dir, "carry_back.tsv"), "w") as f:
    f.write("group\tclass\tcalls(hap x call)\tshare_of_group\n")
    for gr in ("south", "north", "T066p"):
        tot = sum(v for (x, c), v in cls_n.items() if x == gr)
        for c in ("florida_position", "in_florida_lacking_seq_anchored", "no_florida_position"):
            f.write(f"{gr}\t{c}\t{cls_n[(gr, c)]}\t{cls_n[(gr, c)] / max(1, tot):.4f}\n")
    tot = sum(len(s) for s in cls_sites.values())
    for c, s in cls_sites.items(): f.write(f"unique_sites\t{c}\t{len(s)}\t{len(s) / max(1, tot):.4f}\n")
with open(os.path.join(a.out_dir, "agreement.tsv"), "w") as f:
    f.write("group\titem\tvalue\n")
    for (gr, k), v in sorted(agr.items()): f.write(f"{gr}\t{k}\t{v}\n")
    for gr in ("south", "north", "T066p"):
        f.write(f"{gr}\tvar_site_agreement\t{agr[(gr, 'var_site_agree')] / max(1, agr[(gr, 'var_site_both_cells')]):.5f}\n")
        f.write(f"{gr}\tall_column_agreement\t{agr[(gr, 'all_agree')] / max(1, agr[(gr, 'both_callable_cells')]):.6f}\n")
print(open(os.path.join(a.out_dir, "cells_by_group.tsv")).read())
print(open(os.path.join(a.out_dir, "carry_back.tsv")).read())
print(open(os.path.join(a.out_dir, "agreement.tsv")).read())
