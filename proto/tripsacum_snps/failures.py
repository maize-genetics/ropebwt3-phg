#!/usr/bin/env python3
"""Failure gallery: 3 examples per failure category with a base-level alignment excerpt (aln.txt), what is needed for a
to-scale locus diagram (locus.tsv) and a short note (note.txt); index.tsv and counts.tsv.

    failures.py --proto PROTO_DIR --gff REF.gff --lift panel.k50_s200.lift --lens panel.len.txt --out PROTO_DIR/failures

Runs read (all under PROTO_DIR): pilot (original copy rule), pilot_refnorm (reference-only normalisation), pilot_syn
(tie rule + synteny), pilot_lift (lift-guided, current); relocate/ tables; pilot_lift/clustered, cds_indels.tsv,
synfail.tsv. Examples are picked by rules written next to each category (first choices), preferring full assemblies.
"""
import argparse, collections, gzip, os, pickle, sys, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, read_gff, parse_cigar, refmap, Lift, lift_chain, repeat_representations, repeat_mask, allele_keys, need, span
ap = argparse.ArgumentParser()
for x in ("proto", "gff", "lift", "lens", "out"): ap.add_argument("--" + x, required=True)
a = ap.parse_args(); P = a.proto; OUT = a.out; os.makedirs(OUT, exist_ok=True)
genes = [l.strip() for l in open(f"{P}/pilot_genes.tsv")][1:]
GFF = read_gff(a.gff, set(genes)); LIFT = Lift(a.lift, a.lens)
_pk = {}
def load(run, g):
    k = (run, g)
    if k not in _pk:
        if len(_pk) > 200: _pk.clear()
        _pk[k] = pickle.load(gzip.open(f"{P}/{run}/genes/{g}.pkl.gz"))
    return _pk[k]
CL = collections.defaultdict(list)
for l in open(f"{P}/relocate/clusters.tsv").readlines()[1:]:
    g, h, ctg, s, e, cv = l.rstrip("\n").split("\t"); CL[(g, h)].append((ctg, int(s), int(e), float(cv)))
def cells(fn):
    d = {}
    for l in open(fn).readlines()[1:]:
        x = l.rstrip("\n").split("\t"); d[(x[0], x[1])] = x
    return d
RUNCELLS = {"pilot": f"{P}/../pangenome_rb/rb_presence_cells.tsv", "pilot_refnorm": f"{P}/../pangenome_rb/rb_presence_cells.tsv",
            "pilot_syn": f"{P}/relocate/cells_syn_reloc098.tsv", "pilot_lift": f"{P}/relocate/cells_lift.tsv"}
_cc = {}
def chosen(run, g, h):
    if run not in _cc:
        d = {}
        for l in open(RUNCELLS[run]):
            x = l.rstrip("\n").split("\t")
            if x[0] in GFF: d[(x[0], x[1])] = x
        _cc[run] = d
    x = _cc[run].get((g, h)); return (x[8], int(x[9]), int(x[10])) if x and x[8] else None

# ------------------------------------------------------------------ rendering
def columns(R, H, blocks):
    """Alignment columns (ref pos or None, ref char, hap char) over all blocks; gaps between blocks are skipped."""
    cols = []
    for rs, hs, cig in blocks:
        r, h = rs, hs
        for n, op in parse_cigar(cig):
            for k in range(n):
                if op in "=XM": cols.append((r, R[r], H[h])); r += 1; h += 1
                elif op == "D": cols.append((r, R[r], "-")); r += 1
                else: cols.append((None, "-", H[h])); h += 1
    return cols
def compress(cols, maxins=60):
    out = []; i = 0
    while i < len(cols):
        if cols[i][0] is None:
            j = i
            while j < len(cols) and cols[j][0] is None: j += 1
            if j - i > maxins:
                out += cols[i:i + 25] + [(None, "-", c) for c in f"[{j - i}bp]"] + cols[j - 25:j]
            else: out += cols[i:j]
            i = j
        elif cols[i][2] == "-":
            j = i
            while j < len(cols) and cols[j][2] == "-" and cols[j][0] is not None: j += 1
            if j - i > maxins:
                out += cols[i:i + 25] + [(None, ".", c) for c in f"[-{j - i}bp]"] + cols[j - 25:j]
            else: out += cols[i:j]
            i = j
        else: out.append(cols[i]); i += 1
    return out
def pair_aln(R, R0, H, blocks, center, width=240, label="hap"):
    cols = columns(R, H, blocks); c0 = center - R0
    idx = [i for i, c in enumerate(cols) if c[0] is not None]
    if not idx: return "(no aligned columns)\n"
    k = min(range(len(idx)), key=lambda i: abs(cols[idx[i]][0] - c0)); mid = idx[k]
    cols = compress(cols[max(0, mid - width // 2):mid + width // 2])
    lines = []
    for b in range(0, len(cols), 80):
        blk = cols[b:b + 80]; first = next((c[0] for c in blk if c[0] is not None), None)
        lines.append(f"ref {R0 + first + 1 if first is not None else '?':>11} " + "".join(c[1] for c in blk))
        lines.append(" " * 16 + "".join("|" if c[1] == c[2] and c[1] != "-" else " " for c in blk))
        lines.append(f"{label[:15]:>15} " + "".join(c[2] for c in blk) + "\n")
    return "\n".join(lines)
def refview(d, haps, center, width=240, mark=None):
    """Reference-anchored rows: one char per reference position (base, '-' deleted, '.' not aligned, lowercase base =
    an insertion follows; insertions listed below). mark = (hapA, hapB): '^' where they differ."""
    R0, R = d["R0"], d["ref"]; c0 = center - R0; lo = max(0, c0 - width // 2); hi = min(len(R), lo + width)
    rows = {}; ins = []
    for h in haps:
        hh = d["haps"][h]; row = ["."] * (hi - lo)
        if hh["intervals"]:
            for rs, hs, cig in hh["blocks"]:
                r, q = rs, hs
                for n, op in parse_cigar(cig):
                    if op in "=XM":
                        for k in range(n):
                            if lo <= r + k < hi: row[r + k - lo] = hh["hapseq"][q + k]
                        r += n; q += n
                    elif op == "D":
                        for k in range(n):
                            if lo <= r + k < hi: row[r + k - lo] = "-"
                        r += n
                    else:
                        if lo <= r - 1 < hi:
                            row[r - 1 - lo] = row[r - 1 - lo].lower(); s = hh["hapseq"][q:q + n]
                            ins.append(f"{h}: insertion of {n} bp after ref {R0 + r} ({s[:40]}{'...' if n > 40 else ''})")
                        q += n
        rows[h] = row
    out = []
    for b in range(0, hi - lo, 80):
        out.append(f"{'ref ' + str(R0 + lo + b + 1):>22} " + R[lo + b:min(hi, lo + b + 80)])
        for h in haps: out.append(f"{h[:22]:>22} " + "".join(rows[h][b:b + 80]))
        if mark:
            A, B = rows[mark[0]], rows[mark[1]]
            out.append(" " * 23 + "".join("^" if A[i].upper() != B[i].upper() or (A[i].islower() != B[i].islower()) else " " for i in range(b, min(hi - lo, b + 80))))
        out.append("")
    return "\n".join(out) + ("\n" + "\n".join(ins) + "\n" if ins else "")

def locus(path, g, haps, run, extra_clusters=None):
    d = load(run, g); ann = GFF[g]; R0, R1 = d["R0"], d["R1"]; chrom = d["chrom"]
    rows = ["section\tname\tstart\tend\ttype\tvalue\tnote",
            f"reference\t{REF}_{chrom}\t{R0 + 1}\t{R1}\tregion\t\tgene +/- 1 kb", f"reference\t{g}\t{ann['start0'] + 1}\t{ann['end']}\tgene\t{ann['strand']}\t"]
    for s, e in ann["cds"]: rows.append(f"reference\t{g}\t{s + 1}\t{e}\tCDS\t\t")
    for k in ("utr5", "utr3"):
        for s, e in ann[k]: rows.append(f"reference\t{g}\t{s + 1}\t{e}\t{k}\t\t")
    for h in haps:
        ch = chosen(run, g, h)
        for ctg, s, e, cv in sorted(CL.get((g, h), []), key=lambda x: -x[3]):
            rows.append(f"{h}\t{ctg}\t{s + 1}\t{e}\tkmer_cluster\t{cv:.3f}\t{'chosen' if ch and ch[0] == ctg and ch[1] == s else ''}")
        if ch and not any(c[0] == ch[0] and c[1] == ch[1] for c in CL.get((g, h), [])):
            rows.append(f"{h}\t{ch[0]}\t{ch[1] + 1}\t{ch[2]}\tchosen_window\t\tlift interval or fallback")
        if h != REF:
            r, c = LIFT.points(h, chrom, R0 - 50000, R1 + 50000); chn = lift_chain(r, c) if len(r) else None
            inn = set(chn[1]) if chn else set()
            for i in range(len(r)):
                rows.append(f"{h}\tlift_anchor\t{int(r[i]) + 1}\t{int(c[i]) + 1}\tlift_anchor_ref_carrier\t{'pass' if i in inn else 'fail'}\tchain orientation {('+' if chn[0] == 1 else '-') if chn else '.'}")
        hh = d["haps"][h]
        for s, e in hh["intervals"]: rows.append(f"{h}\taligned\t{s + 1}\t{e}\taligned_interval\t{hh['status']}\t{hh.get('mode', '')}")
        for v in hh["variants"]:
            if v[3] in ("INS", "DEL"): rows.append(f"{h}\tevent\t{v[0] + 1}\t{v[0] + 1 + (v[4] if v[3] == 'DEL' else 0)}\t{v[3]}\t{v[4]}\t{v[5]}")
    open(os.path.join(path, "locus.tsv"), "w").write("\n".join(rows) + "\n")

INDEX = []
def example(cat, n, g, haps, run, center, summary, note, aln_text=None, mark=None):
    path = os.path.join(OUT, cat, f"{n}_{g}_{haps[-1]}"); os.makedirs(path, exist_ok=True)
    d = load(run, g)
    if aln_text is None:
        if len(haps) == 1:
            h = d["haps"][haps[0]]
            aln_text = pair_aln(d["ref"], d["R0"], h.get("hapseq", ""), h["blocks"], center, label=haps[0]) if h["blocks"] else "(not aligned)\n"
        else: aln_text = refview(d, haps, center, mark=mark)
    hdr = f"# {g} {d['chrom']}:{d['R0'] + 1}-{d['R1']} run {run}; centred on {d['chrom']}:{center + 1}\n"
    open(os.path.join(path, "aln.txt"), "w").write(hdr + aln_text)
    locus(path, g, haps, run); open(os.path.join(path, "note.txt"), "w").write(note.strip() + "\n")
    INDEX.append((cat, path, g, haps[-1], summary)); print(cat, n, g, haps[-1], summary)

COUNTS = []
FULL = lambda h: not h.startswith("T066p")
# ------------------------------------------------------------------ (a) wrong copy (tandem paralog)
cat = "a_wrong_copy_tandem_paralog"
for i, g in enumerate(("chr9_gene_1570", "chr7_gene_1021")):
    d = load("pilot", g); h = d["haps"][REF]; ws = h.get("ws")
    v = h["variants"]; c = v[0][0] if v else d["R0"] + 500
    example(cat, i + 1, g, [REF], "pilot", c, f"Florida a self check: in-place cluster at {ws} is a tandem paralog {abs(ws - d['R0']) // 1000} kb away; {len(v)} false variants",
            f"""Before the tie rule, the k-mer locator took the first of two equally covered clusters for Florida a, a tandem copy
{abs(ws - d['R0']) // 1000} kb upstream, so the reference was aligned to its paralog and gave {len(v)} false variants. The k-mer coverage
cannot separate near-identical tandem copies. Fixed by the tie rule (prefer the cluster collinear with the neighbouring
genes) and by lift-guided locating, which takes the copy between syntenic flank anchors.""")
ch = [l.rstrip("\n").split("\t") for l in open(f"{P}/relocate/cells_relocated_near098.tsv.changed.tsv")][1:]
pick = [x for x in ch if x[0] == "chr1_gene_3668" and x[1] == "T007p-copy2"]
if pick:
    g, h = pick[0][0], pick[0][1]; d = load("pilot", g); hh = d["haps"][h]
    c = hh["variants"][len(hh["variants"]) // 2][0] if hh["variants"] else d["R0"] + 1000
    example(cat, 3, g, ["C050-T007", "T007p-copy1", h], "pilot", c, "T007p-copy2 located on a tandem copy; its four gametes match the other copy",
            f"""The old rule placed T007p-copy2 on a different tandem copy ({pick[0][2]}) than the one the tie rule picks ({pick[0][3]}),
so C050-T007 showed 33 discordant calls against its nearer parent copy here. Both clusters have nearly equal k-mer coverage.
The tie rule (neighbour collinearity) and lift-guided locating choose the copy that the gametes match (0 discordant calls).""", mark=("C050-T007", h))
COUNTS.append((cat, 156, "cells whose copy the tie rule (near-tie >= 0.98, neighbour collinearity) changed, incl. 2 Florida a self-check genes; 366 near-ties"))

# ------------------------------------------------------------------ (b) located copy rejected by synteny although real
cat = "b_synteny_rejected_real"
syn = {}
for l in open(f"{P}/relocate/cells_syn_reloc098.tsv.synteny.tsv").readlines()[1:]:
    x = l.rstrip("\n").split("\t"); syn[(x[0], x[1])] = x
def low_div(run, g, h):
    hh = load(run, g)["haps"][h]; L = sum(e - s for s, e in hh["intervals"]); return L, sum(1 for v in hh["variants"] if v[3] == "SNP") / max(1, L) * 1000
cands = [("chr8_gene_1129", None, "downstream flank not collinear in 21 of 23 haplotypes (gene at a breakpoint)"), ("chr17_gene_1283", "C009-T009", "upstream flank not collinear (gene at a breakpoint)"),
         ("chr4_gene_1658", "C050-T102", "no 3-anchor run in the window used by the filter; recovered by lift-guided locating")]
def first_fail(g):
    return next((k[1] for k, x in sorted(syn.items()) if k[0] == g and x[2] == "0" and FULL(k[1]) and load("pilot", g)["haps"][k[1]]["intervals"]), None)
cands = [(g, h if h and syn.get((g, h), ["", "", "1"])[2] == "0" else first_fail(g), why) for g, h, why in cands]
_med = {}
def median_div(h):
    if h not in _med:
        v = [low_div("pilot", g, h) for g in genes[::10]]; v = sorted(x[1] for x in v if x[0] > 1000); _med[h] = v[len(v) // 2] if v else float("nan")
    return _med[h]
for i, (g, h, why) in enumerate(cands):
    if h is None: continue
    s = syn.get((g, h)); L, dv = low_div("pilot", g, h)
    run = "pilot"; d = load(run, g); c = (d["R0"] + d["R1"]) // 2
    example(cat, i + 1, g, [h], run, c, f"copy aligned over {L} bp at {dv:.1f} SNPs/kb but failed synteny (anchors left {s[3] if s else '?'}, right {s[4] if s else '?'}): {why}",
            f"""The k-mer copy of {g} in {h} aligns over {L} bp with {dv:.1f} SNPs per kb (median of {h} over every 10th pilot gene: {median_div(h):.1f}); whether it is the orthologous copy is not certain,
but the synteny filter rejected it (consistent anchors left {s[3] if s else '?'}, right {s[4] if s else '?'}): {why}.
The filter asks for ordered lift anchors on both sides within 50 kb; a structural difference in one flank removes them.
A fix is to accept one-sided synteny when the alignment itself is good, or to widen the flank window; not tested.""")
nfail = sum(1 for x in syn.values() if x[2] == "0"); rec = 0
for (g, h), x in syn.items():
    if x[2] == "0" and load("pilot_lift", g)["haps"][h]["intervals"]: rec += 1
COUNTS.append((cat, nfail, f"located cells failing the synteny filter in pilot_syn; {rec} of them aligned in pilot_lift (lift-guided)"))

# ------------------------------------------------------------------ (c) clustered discordance gamete vs parent
cat = "c_clustered_gamete_vs_parent"
cl = [l.rstrip("\n").split("\t") for l in open(f"{P}/pilot_lift/clustered/clustered.tsv")][1:]
def first(pred):
    return next((r for r in cl if pred(r)), None)
for i, (lab, r) in enumerate((("switch", first(lambda r: r[5] == "i_switch" and r[0] == "chr1_gene_4527")),
                              ("wrong locus", first(lambda r: r[6].startswith("other cluster matches"))),
                              ("neither copy (no low-complexity case was found)", first(lambda r: r[5] == "ii_neither" and "nearest haplotype C" in r[6])))):
    if not r: continue
    g, gm = r[0], r[1]; d = load("pilot_lift", g)
    dd = [v for v in d["haps"][gm]["variants"]]
    other = [v[0] for v in d["haps"][r[2]]["variants"]]
    pos = sorted(set(v[0] for v in dd) ^ set(other)); c = pos[len(pos) // 2] if pos else (d["R0"] + d["R1"]) // 2
    m = re.search(r"breakpoint (\S+)", r[6])
    if m: c = int(m.group(1).split(":")[1].split("-")[0])
    notes = {"switch": lambda: f"{gm} matches one parent copy on one side of {m.group(1) if m else '?'} and the other copy beyond it ({r[6]}). A crossover in this gene in the gamete, or a phase switch in the parent assembly; which one is not known.",
            "wrong locus": lambda: f"The gamete matches neither chosen parent copy, but it matches another k-mer cluster of the gene in a parent copy ({r[6].split(': ', 1)[1]}). One of the assemblies holds two copies and the locator chose different ones; lift-guided locating did not separate them because both lie between the same flank anchors (not verified).",
            "neither copy (no low-complexity case was found)": lambda: f"{r[6]}. The gamete differs from both parent copies along the gene and has no matching alternative cluster; the nearest haplotype is another gamete, so the parent copy assemblies are the likely source here (not verified)."}
    note = notes[lab]()
    example(cat, i + 1, g, [REF, "T007p-copy1", "T007p-copy2", gm], "pilot_lift", c, f"{lab}: {r[3]} calls in {r[4]} bp vs {r[2]}", note, mark=(gm, r[2]))
cc = collections.Counter(r[5] for r in cl)
COUNTS.append((cat, len(cl), "gamete x gene pairs with >= 5 discordant calls and > 1/kb vs the nearer parent copy (pilot_lift); " + ", ".join(f"{k} {v}" for k, v in cc.items()) + "; low complexity 0"))

# ------------------------------------------------------------------ (d) T020 all three differ
cat = "d_t020_all_three_differ"
T20 = ("Td-C062-T020", "C070-T020", "C076-T020"); found = []
def dcount(d, A, B):
    hA, hB = d["haps"][A], d["haps"][B]
    J = [(max(s, s2), min(e, e2)) for s, e in hA["intervals"] for s2, e2 in hB["intervals"] if max(s, s2) < min(e, e2)]
    if sum(e - s for s, e in J) < 1000: return None, []
    cl_ = lambda vs: [v for v in vs if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)]
    ka, kb = allele_keys([cl_(hA["variants"]), cl_(hB["variants"])]); A_ = {k: v for k, v in ka}; B_ = {k: v for k, v in kb}
    return len(A_.keys() ^ B_.keys()), [A_[k] for k in A_.keys() - B_.keys()] + [B_[k] for k in B_.keys() - A_.keys()]
ndiff = 0
for g in genes:
    d = load("pilot_lift", g); res = [dcount(d, T20[i], T20[j]) for i in range(3) for j in range(i + 1, 3)]
    if all(x[0] is not None for x in res) and all(x[0] > 0 for x in res):
        ndiff += 1
        if min(x[0] for x in res) >= 3: found.append((g, res))
for i, (g, res) in enumerate(found[:3]):
    d = load("pilot_lift", g); c = res[0][1][0][0]
    example(cat, i + 1, g, [REF] + list(T20), "pilot_lift", c, f"pairwise discordant calls {[x[0] for x in res]}",
            f"""The three T020 gametes come from one plant with two haplotypes, so two of them should be identical, but here the pairs
differ by {[x[0] for x in res]} calls. Possible causes: wrong copy in one assembly, assembly errors, or an aneuploid/mixed
sample; which applies is not known. Columns marked ^ differ between C070-T020 and C076-T020.""", mark=("C070-T020", "C076-T020"))
COUNTS.append((cat, ndiff, "genes with all three T020 pairs jointly aligned >= 1 kb and no identical pair (pilot_lift)"))

# ------------------------------------------------------------------ (e) repeat indel with two representations
cat = "e_repeat_indel_two_representations"
picked = {"homopolymer": [], "microsatellite": []}; nev = nmu = 0
names = None
for g in genes:
    d = load("pilot_lift", g); R0 = d["R0"]; names = list(d["haps"])
    haps = [(d["haps"][n].get("hapseq") or "", d["haps"][n]["blocks"], [(v[0] - R0,) + tuple(v[1:]) for v in d["haps"][n]["variants"]]) for n in names]
    e, m_, det = repeat_representations(d["ref"], haps); nev += e; nmu += m_
    for s, e2, nm, nr in det:
        seg = d["ref"][s:e2]; k = "homopolymer" if len(set(seg)) == 1 else "microsatellite"
        if len(picked[k]) < 2 and all(x[0] != g for x in picked[k]): picked[k].append((g, s + R0, e2 + R0))
i = 0
for k in ("homopolymer", "microsatellite"):
    for g, s, e2 in picked[k]:
        i += 1
        if i > 3: break
        d = load("pilot_lift", g); R0 = d["R0"]
        # haplotypes with the same local sequence but different calls
        groups = collections.defaultdict(list)
        for n in names:
            hh = d["haps"][n]
            if not hh["blocks"]: continue
            m = refmap(hh["blocks"]); w0, w1 = s - 5 - R0, e2 + 5 - R0
            if (w0 - 1) in m and w1 in m:
                loc = hh["hapseq"][m[w0 - 1] + 1:m[w1]]
                vs = tuple(sorted((v[0] + 1, v[1], v[2]) for v in hh["variants"] if need(v)[0] < e2 + 5 and need(v)[1] > s - 5))
                groups[loc].append((n, vs))
        multi = [(loc, mem) for loc, mem in groups.items() if len({vs for n, vs in mem}) > 1]
        txt = ""
        if multi:
            loc, mem = multi[0]; reps = collections.defaultdict(list)
            for n, vs in mem: reps[vs].append(n)
            txt = f"local haplotype sequence {loc}\n" + "\n".join(f"  calls {list(vs)}: {', '.join(ns)}" for vs, ns in reps.items()) + "\n\n"
            hs = [list(reps.values())[0][0], list(reps.values())[1][0]]
        else: hs = names[1:3]
        example(cat, i, g, [REF] + hs, "pilot_lift", (s + e2) // 2, f"{k} {d['ref'][s - R0:e2 - R0][:20]} at {d['chrom']}:{s + 1}: same local sequence, two call sets",
                f"""Haplotypes with the same sequence across this {k} carry different variant calls, because the pairwise alignments
place the indel and a neighbouring substitution differently and the haplotype-aware left shift stops at the substitution.
A fix is to call repeats jointly (realign all haplotypes of the window to one another, or normalise against the
haplotype sequence class); not tested.""",
                aln_text=txt + refview(d, [REF] + hs, (s + e2) // 2, width=160, mark=(hs[0], hs[1])))
COUNTS.append((cat, nmu, f"simple-repeat indel events (same local sequence in >= 2 haplotypes) with > 1 call set, pilot_lift; of {nev} events"))

# ------------------------------------------------------------------ (f) out-of-frame CDS indels, complete Zea-shared models
cat = "f_out_of_frame_cds_indel"
ci = [l.rstrip("\n").split("\t") for l in open(f"{P}/pilot_lift/cds_indels.tsv")]; hd = ci[0]; ci = [dict(zip(hd, r)) for r in ci[1:]]
oof = [r for r in ci if r["in_frame"] == "0"]
sel = [("assembly base error (private homopolymer)", next((r for r in oof if r["homopolymer"] == "1" and r["carriers"] == "1"), None)),
       ("shared across independent plants", next((r for r in oof if int(r["plants"]) >= 3 and r["type"] in ("del", "ins")), None)),
       ("compensating pair", next((r for r in oof if r["compensating"] == "1"), None))]
G = np.load(f"{P}/pilot_lift/geno.npz"); GN = G["geno"]; NAMES = list(G["names"])
for i, (lab, r) in enumerate(sel):
    if not r: continue
    car = [NAMES[j] for j in np.where(GN[int(r["site"])] == 1)[0]]; non = [n for n in NAMES if n not in car and n != REF][:1]
    pos0 = int(r["pos"]) - 1
    example(cat, i + 1, r["gene"], [REF] + car[:3] + non, "pilot_lift", pos0, f"{lab}: {r['ref'][:10]}>{r['alt'][:10]} carriers {len(car)} ({r['plants']} plants)",
            {"assembly base error (private homopolymer)": f"A {r['length']}-bp indel in a homopolymer of a conserved CDS, carried only by {', '.join(car)}. It shifts the frame of a Zea-shared gene and no other assembly has it, so a base error of that assembly is the likely cause (not verified with reads).",
             "shared across independent plants": f"This out-of-frame indel is carried by {len(car)} haplotypes from {r['plants']} plants that were assembled independently, so it is probably real; the model may be wrong here or the allele may be a loss of function (not known).",
             "compensating pair": "This indel is paired with a second indel within 30 bp in the same CDS segment in every carrier, and together they keep the frame; counted as in frame."}[lab])
COUNTS.append((cat, len(oof), f"out-of-frame CDS indel rows in complete Zea-shared models (pilot_lift); private {sum(r['carriers'] == '1' for r in oof)}, homopolymer {sum(r['homopolymer'] == '1' for r in oof)}, >= 2 plants {sum(int(r['plants']) >= 2 for r in oof)}, compensating {sum(r['compensating'] == '1' for r in oof)}"))

# ------------------------------------------------------------------ (g) doubtful <INS> >= 10 kb from a segment alignment
cat = "g_doubtful_large_insertion"
gl = []; nseg = 0; nall = 0
for g in genes:
    d = load("pilot_lift", g)
    for h, hh in d["haps"].items():
        for v in hh["variants"]:
            if v[3] == "INS" and v[4] >= 10000:
                nall += 1
                if hh.get("mode") == "segments": nseg += 1; gl.append((g, h, v))
gl.sort(key=lambda x: (not FULL(x[1]), -x[2][4])); seen = set(); k = 0
for g, h, v in gl:
    if g in seen: continue
    seen.add(g); k += 1
    if k > 3: break
    example(cat, k, g, [h], "pilot_lift", v[0], f"<INS> {v[4]} bp at {load('pilot_lift', g)['chrom']}:{v[0] + 1} from a segment alignment",
            f"""A {v[4]}-bp insertion called in {h} inside an alignment made in segments between chain anchors. The segments join
k-mer anchors that may lie on different copies or across a rearrangement, so the 'insertion' may be unrelated sequence
between two anchors rather than an inserted element. A fix is to require the inserted sequence to be bounded by anchors
that are also lift-collinear, or to report such events as breakpoints; not tested.""")
COUNTS.append((cat, nseg, f"<INS> >= 10 kb calls from segment alignments (pilot_lift); all <INS> >= 10 kb calls {nall}"))

# ------------------------------------------------------------------ (h) score cap / partial
cat = "h_capped_or_partial"
pc = []
for g in genes:
    d = load("pilot_lift", g)
    for h, hh in d["haps"].items():
        if hh["status"] in ("partial", "capped"): pc.append((g, h, hh))
pc.sort(key=lambda x: not FULL(x[1])); seen = set(); k = 0
for g, h, hh in pc:
    if g in seen: continue
    seen.add(g); k += 1
    if k > 3: break
    d = load("pilot_lift", g); iv = hh["intervals"]; c = iv[0][1] if iv else (d["R0"] + d["R1"]) // 2
    example(cat, k, g, [h], "pilot_lift", c, f"{hh['status']}: {hh.get('n_seg_failed', '?')} of {hh.get('n_seg', '?')} segments failed the score cap; aligned {iv}",
            f"""The whole-region alignment hit the score cap, and in segments {hh.get('n_seg_failed', '?')} of {hh.get('n_seg', '?')} failed too, so part of
the region is missing in {h}. The cap (0.25 x length + length difference + 1000) treats very divergent or rearranged
sequence as unalignable. Whether the failed part is a real divergent haplotype or a wrong window is not known.""")
COUNTS.append((cat, len(pc), "gene x haplotype cells with status partial or capped (pilot_lift)"))

# ------------------------------------------------------------------ (i) reference-only normalisation breaking a haplotype
cat = "i_refnorm_breaks_haplotype"
g, h = "chr2_gene_296", "Td-C062-T156"; d = load("pilot_refnorm", g); dl = load("pilot_lift", g)
vr = sorted(d["haps"][h]["variants"]); bad = None; prev = None
for v in vr:
    if prev and prev[3] in ("del", "DEL") and v[0] <= prev[0] + prev[4]: bad = (prev, v); break
    prev = v
c = bad[1][0] if bad else d["R0"] + 2000
txt = f"reference-only normalisation (pilot_refnorm) calls: {bad[0][:5]} and {bad[1][:5]}: the deletion covers the SNP of the same haplotype\n"
txt += "haplotype-aware calls (pilot_lift) here: " + str([v[:5] for v in dl["haps"][h]["variants"] if abs(v[0] - c) < 120]) + "\n\n"
example(cat, 1, g, [h], "pilot_refnorm", c, "reference-only left shift moves a 69-bp <DEL> over the haplotype's own SNP",
        """With bcftools-norm-style normalisation against the reference alone, the 69-bp deletion is shifted left across a SNP of
the same haplotype, so the call set no longer spells the haplotype (4,653 of 26,320 intervals failed the rebuild check).
Haplotype-aware left alignment (shift only through matching bases) fixes it and is now the default.""", aln_text=txt + pair_aln(d["ref"], d["R0"], d["haps"][h]["hapseq"], d["haps"][h]["blocks"], c, label=h))
COUNTS.append((cat, 4653, "aligned intervals failing the rebuild check under reference-only normalisation (pilot_refnorm); 0-3 with haplotype-aware"))

# ------------------------------------------------------------------ (j) start codon / splice site changes in complete Zea-shared models
cat = "j_start_or_splice_change"
mods = {}
for l in open(f"{P}/pilot_lift/gene_models.tsv").readlines()[1:]:
    x = l.rstrip("\n").split("\t"); mods[x[0]] = x
keep = {g for g, x in mods.items() if x[8] == "1" and x[11] == "complete" and x[12] == "1"}
st = [l.rstrip("\n").split("\t") for l in open(f"{P}/pilot_lift/sites.tsv")]; sh = {k: i for i, k in enumerate(st[0])}; st = st[1:]
def plant(n):
    if n.startswith("Td-FL"): return "FL"
    if n.endswith("T020"): return "T020"
    if n.startswith("Td-Pete2"): return "Pete2"
    if n.startswith("T007p") or n.endswith("-T007"): return "T007"
    if n.startswith("T066p"): return "T066"
    return n
ev = [r for r in st if r[sh["gene"]] in keep and (r[sh["cds_effect"]] == "start_lost" or r[sh["region_class"]].startswith("splice"))]
real = art = None
for r in ev:
    car = [NAMES[j] for j in np.where(GN[int(r[sh["site"]])] == 1)[0]]; npl = len({plant(n) for n in car})
    if real is None and npl >= 3 and r[sh["type"]] == "SNP": real = (r, car)
    if art is None and len(car) == 1 and (car[0].startswith("T066p") or r[sh["in_simple_repeat"]] == "1"): art = (r, car)
for i, (lab, x) in enumerate((("believed real", real), ("believed artifact", art))):
    if not x: continue
    r, car = x; g = r[sh["gene"]]; pos0 = int(r[sh["pos"]]) - 1; non = [n for n in NAMES if n not in car and n != REF][:1]
    kind = r[sh["cds_effect"]] or r[sh["region_class"]]
    example(cat, i + 1, g, [REF] + car[:3] + non, "pilot_lift", pos0, f"{lab}: {kind} {r[sh['ref']][:8]}>{r[sh['alt']][:8]} carriers {len(car)}",
            (f"A {kind} change carried by {len(car)} haplotypes from {len({plant(n) for n in car})} independently assembled plants in a complete Zea-shared model; shared across plants, so probably real (its effect on the protein is not known)."
             if lab == "believed real" else
             f"A {kind} change carried only by {car[0]}{' (a T066p gamete, the assemblies with the most private frameshifts)' if car[0].startswith('T066p') else ''}{' inside a simple repeat' if r[sh['in_simple_repeat']] == '1' else ''}; private, so an assembly error is the more likely explanation (not verified with reads)."))
COUNTS.append((cat, len(ev), "start_lost or splice-site allele rows in complete Zea-shared models (pilot_lift)"))

with open(os.path.join(OUT, "index.tsv"), "w") as o:
    o.write("category\texample_dir\tgene\thaplotype\tsummary\n"); [o.write("\t".join(map(str, r)) + "\n") for r in INDEX]
with open(os.path.join(OUT, "counts.tsv"), "w") as o:
    o.write("category\tcount\thow_counted\n"); [o.write(f"{c}\t{n}\t{h}\n") for c, n, h in COUNTS]
print(open(os.path.join(OUT, "counts.tsv")).read())
