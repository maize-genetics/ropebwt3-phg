#!/usr/bin/env python3
"""Acceptance metrics a-e and g for the pilot (f, speed, is in speed.py).

    metrics.py --in PILOT_DIR --genes pilot_genes.tsv --assemblies assemblies_fasta.tsv --gff REF.gff --out PILOT_DIR

a self check; b T007 parent copies vs its four gametes; c T020 three gametes; d presence; e annotation classes,
nucleotide diversity (Nei-Gojobori synonymous / nonsynonymous sites), CDS indels, start codons, splice sites;
g chr17_gene_781 large insertion; plus simple-repeat indel representations over all pilot genes (pairwise route).
Writes metrics.txt. Discordance between two haplotypes = calls (allele keys) present in one and not the other, inside
the intersection of their aligned intervals; each such call counts once.
"""
import argparse, bisect, collections, gzip, os, pickle, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (REF, T066, ONE_PER_PLANT, read_assemblies, read_gff, repeat_mask, allele_keys, need, span, refmap,
                    repeat_representations, revcomp, cds_positions)

ap = argparse.ArgumentParser()
for x in ("in", "genes", "assemblies", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--models", default=""); ap.add_argument("--min-joint", type=int, default=1000, help="min jointly aligned bp for a gene to enter checks b, c")
a = ap.parse_args()
names = [n for n, f in read_assemblies(a.assemblies)]; NI = {n: i for i, n in enumerate(names)}
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
GFF = read_gff(a.gff, set(genes))
FULL = [n for n in names if n not in T066]
OUT = open(os.path.join(a.out, "metrics.txt"), "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")

CODE = {}
bs = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, b1 in enumerate(bs):
    for j, b2 in enumerate(bs):
        for k, b3 in enumerate(bs): CODE[b1 + b2 + b3] = aas[16 * i + 4 * j + k]

def inter(A, B):
    out = []; j = 0
    for s, e in A:
        for s2, e2 in B:
            x, y = max(s, s2), min(e, e2)
            if x < y: out.append((x, y))
    return out

def clip(vs, ivs):
    return [v for v in vs if any(s <= need(v)[0] and need(v)[1] <= e for s, e in ivs)]

def vclass(v):
    return "SNP" if v[3] == "SNP" else "small_indel" if v[3] in ("del", "ins") else "large"

def seq_between(hA, hB, s, e, R0):
    """Do two haplotypes carry the same sequence over reference [s, e) (chrom coords)? Compared between the outermost
    reference bases inside [s, e) that both align by =/X (the joint interval ends can fall inside a deletion)."""
    mA = refmap_cached(hA, 0); mB = refmap_cached(hB, 1)
    lo = next((x for x in range(s - R0, e - R0) if x in mA and x in mB), None)
    hi = next((x for x in range(e - R0 - 1, s - R0 - 1, -1) if x in mA and x in mB), None)
    if lo is None or hi is None or hi < lo: return None
    return hA["hapseq"][mA[lo]:mA[hi] + 1] == hB["hapseq"][mB[lo]:mB[hi] + 1]

_rm = [None, None]
def refmap_cached(h, slot):
    if _rm[slot] is None or _rm[slot][0] is not h: _rm[slot] = (h, refmap(h["blocks"]))
    return _rm[slot][1]

def compare(hA, hB, R0, rep_iv):
    """Discordant calls between two haplotypes inside their joint aligned intervals."""
    J = inter(hA["intervals"], hB["intervals"]); L = sum(e - s for s, e in J)
    if not J: return None
    VA = clip(hA["variants"], J); VB = clip(hB["variants"], J)
    ka, kb = allele_keys([VA, VB])
    A = {k: v for k, v in ka}; B = {k: v for k, v in kb}
    disc = [A[k] for k in A.keys() - B.keys()] + [B[k] for k in B.keys() - A.keys()]
    c = collections.Counter()
    rs = [s for s, e in rep_iv]
    def in_rep(v):
        s, e = need(v); i = bisect.bisect_right(rs, e) - 1
        return i >= 0 and rep_iv[i][1] >= s
    for v in disc: c[(vclass(v), "rep" if in_rep(v) else "norep")] += 1
    repbp = sum(max(0, min(e, e2) - max(s, s2)) for s, e in J for s2, e2 in rep_iv)
    # sequence identity over the joint intervals (alignment-independent check of the calls)
    same_seq = True
    for s, e in J:
        if not seq_between(hA, hB, s, e, R0): same_seq = False; break
    return dict(L=L, n=len(disc), c=c, repbp=repbp, same_seq=same_seq)

# ---------------------------------------------------------------- load
class _Lazy(dict):   # loads a gene's pickle on access, keeps only the most recent ones (memory bounded at genome scale)
    def __missing__(self, g):
        if len(self) > 64: self.clear()
        v = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz"))); self[g] = v; return v
D = _Lazy()

# ---------------------------------------------------------------- a. self check
P("== a. self check: Florida a against itself ==")
nv = 0; alb = 0; tgt = 0; nonN = 0; bad = []
for g in genes:
    d = D[g]; h = d["haps"][REF]; L = d["R1"] - d["R0"]; nN = d["ref"].count("N")
    al = sum(e - s for s, e in h["intervals"]); nv += len(h["variants"]); alb += al; tgt += L; nonN += L - nN
    if h["variants"] or al < L - nN: bad.append((g, len(h["variants"]), al, L - nN, h["status"], h.get("ws"), d["R0"]))
P(f"genes {len(genes)}; variants {nv}; aligned bp {alb} of {nonN} non-N region bp = {alb / nonN:.5f} ({tgt - nonN} N bp in regions)")
P(f"genes failing (variants > 0 or aligned < non-N length): {len(bad)}")
for b in bad: P("   ", b)

# ---------------------------------------------------------------- a2. reconstruction check
P("\n== a2. reconstruction: reference + a haplotype's calls (after normalisation) == its aligned sequence, per aligned interval ==")
ok = badn = 0; ex = []
for g in genes:
    d = D[g]; R0, R = d["R0"], d["ref"]
    for n in names:
        h = d["haps"][n]
        if not h["intervals"] or h.get("n_masked"): continue
        m = refmap(h["blocks"]); vs = sorted(h["variants"], key=lambda v: (v[0], {"SNP": 0, "ins": 1, "INS": 1}.get(v[3], 2)))   # at one anchor: SNP, insertion, deletion
        for s, e in h["intervals"]:
            s0, e0 = s - R0, e - R0
            if s0 not in m or (e0 - 1) not in m: continue
            out = []; p = s0
            for v in vs:
                q = v[0] - R0
                if not (s0 <= q < e0): continue
                if q < p - 1 or (q < p and v[3] == "SNP"): out = None; break                # overlapping calls
                if v[3] == "SNP": out.append(R[p:q]); out.append(v[2]); p = q + 1
                else:
                    out.append(R[p:q + 1]); p = max(p, q + 1)              # anchor base (already emitted if a SNP sits on it)
                    if v[3] in ("del", "DEL"): p = q + 1 + v[4]
                    else: out.append(v[6] if v[3] == "INS" else v[2][1:])
            if out is None: badn += 1; ex.append((g, n, "overlap")); continue
            out.append(R[p:e0])
            if "".join(out) == h["hapseq"][m[s0]:m[e0 - 1] + 1]: ok += 1
            else: badn += 1; ex.append((g, n, s, e))
P(f"intervals reconstructed exactly: {ok}; failed: {badn}; first failures {ex[:5]}")

# ---------------------------------------------------------------- b. T007
def rep_chrom(d):
    return [(s + d["R0"], e + d["R0"]) for s, e in repeat_mask(d["ref"])]
P("\n== b. T007: each gamete vs the nearer parent copy (per gene, min discordant calls), joint aligned >= %d bp ==" % a.min_joint)
copies = ("T007p-copy1", "T007p-copy2"); gams = ("C011-T007", "C023-T007", "C027-T007", "C050-T007")
REPS = {g: rep_chrom(D[g]) for g in genes}
hdr = ["gamete", "genes", "joint_kb", "disc_per_kb", "SNP", "small_indel", "large", "in_rep_per_kb_rep", "out_rep_per_kb_nonrep", "genes_0_disc", "genes_seq_identical", "seq_ident_but_calls_differ", "calls_same_but_seq_differs", "nearer=copy1"]
P("\t".join(hdr))
for gm in gams:
    tot = collections.Counter(); L = 0; repbp = 0; n = 0; z = 0; si = 0; sid = 0; csd = 0; c1 = 0
    for g in genes:
        d = D[g]; hg = d["haps"][gm]; best = None
        for ci, c in enumerate(copies):
            r = compare(hg, d["haps"][c], d["R0"], REPS[g])
            if r is None or r["L"] < a.min_joint: continue
            if best is None or r["n"] / r["L"] < best[0]["n"] / best[0]["L"]: best = (r, ci)
        if best is None: continue
        r, ci = best; n += 1; L += r["L"]; repbp += r["repbp"]; tot.update(r["c"]); c1 += ci == 0
        z += r["n"] == 0; si += r["same_seq"]; sid += r["same_seq"] and r["n"] > 0; csd += (not r["same_seq"]) and r["n"] == 0
    kb = L / 1000; s = sum(tot.values())
    inr = sum(v for k, v in tot.items() if k[1] == "rep"); outr = s - inr
    P("\t".join(map(str, [gm, n, f"{kb:.0f}", f"{s / kb:.3f}", f"{sum(v for k, v in tot.items() if k[0] == 'SNP') / kb:.3f}",
                          f"{sum(v for k, v in tot.items() if k[0] == 'small_indel') / kb:.3f}", f"{sum(v for k, v in tot.items() if k[0] == 'large') / kb:.3f}",
                          f"{inr / (repbp / 1000):.3f}" if repbp else "na", f"{outr / ((L - repbp) / 1000):.3f}", z, si, sid, csd, c1])))
    P("   counts by (class, repeat):", dict(sorted(tot.items())))

# ---------------------------------------------------------------- c. T020
P("\n== c. T020: three gametes of one plant, at least two identical per gene ==")
t20 = ("Td-C062-T020", "C070-T020", "C076-T020")
ok2 = 0; ng = 0; Lc = 0; nc = 0; cc = collections.Counter(); pair_best = collections.Counter(); ok2_seq = 0
for g in genes:
    d = D[g]; rr = {}
    for i in range(3):
        for j in range(i + 1, 3):
            r = compare(d["haps"][t20[i]], d["haps"][t20[j]], d["R0"], REPS[g])
            if r is None or r["L"] < a.min_joint: break
            rr[(i, j)] = r
        else: continue
        break
    if len(rr) < 3: continue
    ng += 1; best = min(rr, key=lambda k: rr[k]["n"] / rr[k]["L"]); r = rr[best]
    ok2 += r["n"] == 0; ok2_seq += any(x["same_seq"] for x in rr.values()); Lc += r["L"]; nc += r["n"]; cc.update(r["c"]); pair_best[best] += 1
P(f"genes with all three pairs jointly aligned >= {a.min_joint} bp: {ng}")
P(f"genes where at least two are identical (0 discordant calls): {ok2} = {ok2 / max(1, ng):.4f}; by sequence identity over joint intervals: {ok2_seq} = {ok2_seq / max(1, ng):.4f}")
P(f"closest pair discordant calls per kb: {nc / (Lc / 1000):.4f} ({nc} calls in {Lc / 1000:.0f} kb); by class {dict(sorted(cc.items()))}")
P(f"closest pair counts {dict((t20[i] + '~' + t20[j], v) for (i, j), v in pair_best.items())}")

# ---------------------------------------------------------------- d. presence
P("\n== d. presence: aligned reference bp over the pilot regions (share of non-N region bp) ==")
tg = sum(D[g]["R1"] - D[g]["R0"] - D[g]["ref"].count("N") for g in genes)
P("assembly\taligned_share\tpresent_share(aligned minus deleted)\tstatus counts")
shares = {}
for n in names:
    al = 0; dl = 0; st = collections.Counter()
    for g in genes:
        h = D[g]["haps"][n]; st[h["status"]] += 1; al += sum(e - s for s, e in h["intervals"])
        dl += sum(v[4] for v in h["variants"] if v[3] in ("del", "DEL"))
    shares[n] = al / tg
    P(f"{n}\t{al / tg:.4f}\t{(al - dl) / tg:.4f}\t{dict(st)}")
P(f"mean aligned share over the 24 full assemblies: {np.mean([shares[n] for n in FULL]):.4f}; over the 23 non-reference full: {np.mean([shares[n] for n in FULL if n != REF]):.4f}")

# ---------------------------------------------------------------- e. annotation
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
def ng_syn_frac(codon, pos):
    if codon not in CODE or CODE[codon] == "*": return None
    s = 0
    for b in "ACGT":
        if b == codon[pos]: continue
        if CODE[codon[:pos] + b + codon[pos + 1:]] == CODE[codon]: s += 1
    return s / 3

sites = [l.rstrip("\n").split("\t") for l in open(os.path.join(a.out, "sites.tsv"))]; hs = sites[0]; sites = sites[1:]
ix = {k: i for i, k in enumerate(hs)}
setdefs = {"full24": FULL, "one_per_plant14": ONE_PER_PLANT}

def section_e(gsub, label, full_table=False):
    gs = set(gsub)
    P(f"\n== e. annotation classes: {label} ({len(gsub)} genes) ==")
    sub = [r for r in sites if r[ix["gene"]] in gs]
    cnt = collections.Counter((r[ix["region_class"]], r[ix["cds_effect"]], r[ix["type"]]) for r in sub)
    if full_table:
        P("region_class\tcds_effect\ttype\tallele_rows")
        for k in sorted(cnt): P("\t".join(k) + f"\t{cnt[k]}")
    c2 = collections.Counter()
    for (rc, ef, ty), v in cnt.items(): c2[ef if ef else rc] += v
    P("allele rows by class: " + ", ".join(f"{k} {c2[k]}" for k in ("synonymous", "nonsynonymous", "stop_gained", "start_lost", "stop_lost",
      "cds_indel_inframe", "cds_indel_frameshift", "splice_donor", "splice_acceptor", "UTR", "intron", "flank")))
    cdsind = [r for r in sub if r[ix["region_class"]] == "CDS" and r[ix["type"]] != "SNP"]
    sm = [r for r in cdsind if r[ix["type"]] in ("del", "ins")]
    m3 = sum(int(r[ix["length"]]) % 3 == 0 for r in cdsind); m3s = sum(int(r[ix["length"]]) % 3 == 0 for r in sm)
    nsnp = sum(c2[k] for k in ("synonymous", "nonsynonymous", "stop_gained", "start_lost", "stop_lost"))
    P(f"CDS indel rows {len(cdsind)}, length multiple of 3 {m3 / max(1, len(cdsind)):.3f}; small only {m3s}/{len(sm)} = {m3s / max(1, len(sm)):.3f}; "
      f"stop_gained {c2['stop_gained']} = {c2['stop_gained'] / max(1, nsnp):.4f} of CDS SNP rows")
    acc = {k: collections.Counter() for k in setdefs}; cells = collections.Counter()
    for g in gsub:
        d = D[g]; R0, R = d["R0"], d["ref"]; ann = GFF[g]; L = len(R); plus = ann["strand"] == "+"
        cls = np.zeros(L, np.int8)                              # 0 flank 1 intron 2 UTR 3 CDS 4 CDS excluded
        s0, e0 = ann["start0"] - R0, ann["end"] - R0; cls[max(0, s0):min(L, e0)] = 1
        for k in ("utr5", "utr3"):
            for s, e in ann[k]: cls[max(0, s - R0):max(0, e - R0)] = 2
        for s, e in ann["cds"]: cls[max(0, s - R0):max(0, e - R0)] = 3
        cpos = [q - R0 for q in cds_positions(ann)]             # transcript order
        tb = lambda q, b=None: (b or R[q]) if plus else COMP[b or R[q]]   # transcript-strand base
        wsyn = np.zeros(L); cod_of = {}
        for i in range(0, len(cpos) - len(cpos) % 3, 3):
            c = "".join(tb(q) for q in cpos[i:i + 3])
            for k in range(3):
                f = ng_syn_frac(c, k)
                if f is None: cls[cpos[i + k]] = 4
                else: wsyn[cpos[i + k]] = f; cod_of[cpos[i + k]] = (c, k)
        has = np.zeros((len(names), L), bool); alt = [dict() for _ in names]
        for j, n in enumerate(names):
            h = d["haps"][n]
            for s, e in h["intervals"]: has[j, s - R0:e - R0] = True
            for v in h["variants"]:
                k, s, e = span(v)
                if k == "D": has[j, max(0, s - R0):max(0, e - R0)] = False
                elif v[3] == "SNP": alt[j][v[0] - R0] = v[2]
        snp_pos = sorted({p for j in range(len(names)) for p in alt[j]})
        for sname, members in setdefs.items():
            J = [NI[n] for n in members]; nd = has[J].sum(0); pairs = nd * (nd - 1) / 2; ok = nd >= 2; A = acc[sname]
            for c, nm in ((1, "intron"), (0, "flank"), (2, "UTR")): A[nm + "_sites"] += ok[cls == c].sum()
            cm = (cls == 3) & ok; A["syn_sites"] += wsyn[cm].sum(); A["nonsyn_sites"] += (1 - wsyn[cm]).sum()
            for p in snp_pos:
                if not ok[p] or cls[p] == 4: continue
                cnts = collections.Counter(alt[j].get(p, R[p]) for j in J if has[j, p]); tot = pairs[p]
                if len(cnts) < 2: continue
                if cls[p] in (0, 1, 2):
                    A[{0: "flank", 1: "intron", 2: "UTR"}[cls[p]] + "_diff"] += (tot - sum(x * (x - 1) / 2 for x in cnts.values())) / tot
                else:
                    cod, k = cod_of[p]; aa = lambda b: CODE.get(cod[:k] + tb(p, b) + cod[k + 1:])
                    ks = list(cnts); sd = nn = 0.0
                    for x in range(len(ks)):
                        for y in range(x + 1, len(ks)):
                            if aa(ks[x]) == aa(ks[y]): sd += cnts[ks[x]] * cnts[ks[y]]
                            else: nn += cnts[ks[x]] * cnts[ks[y]]
                    A["syn_diff"] += sd / tot; A["nonsyn_diff"] += nn / tot
        # start codon (all 26 non-reference haplotypes)
        if len(cpos) >= 3 and "".join(tb(q) for q in cpos[:3]) == "ATG":
            lo, hi = min(cpos[:3]) + R0, max(cpos[:3]) + 1 + R0
            for n in names:
                if n == REF: continue
                h = d["haps"][n]
                if not any(s <= lo - 1 and hi + 1 <= e for s, e in h["intervals"]): continue
                ch = any((span(v)[0] != "I" and span(v)[1] < hi and span(v)[2] > lo) or (span(v)[0] == "I" and lo < span(v)[1] < hi) for v in h["variants"])
                cells["start"] += 1; cells["start_ch"] += ch
        elif cpos: cells["ref_not_atg"] += 1
        for s, e in ann["introns"]:
            don, acc_ = ((s, s + 2), (e - 2, e)) if plus else ((e - 2, e), (s, s + 2))
            dn = R[don[0] - R0:don[1] - R0]; ac = R[acc_[0] - R0:acc_[1] - R0]
            if not plus: dn, ac = revcomp(dn), revcomp(ac)
            if (dn, ac) != ("GT", "AG"): cells["intr_noncanon"] += 1; continue
            cells["introns"] += 1
            for n in names:
                if n == REF: continue
                h = d["haps"][n]
                if not all(any(s2 <= lo - 1 and hi + 1 <= e2 for s2, e2 in h["intervals"]) for lo, hi in (don, acc_)): continue
                ch = any((span(v)[0] != "I" and span(v)[1] < hi and span(v)[2] > lo) or (span(v)[0] == "I" and lo < span(v)[1] < hi)
                         for v in h["variants"] for lo, hi in (don, acc_))
                cells["spl"] += 1; cells["spl_ch"] += ch
    P("set\tpi_syn\tpi_nonsyn\tpiN/piS\tpi_intron\tpi_UTR\tpi_flank\tsyn_sites\tnonsyn_sites")
    for sname, A in acc.items():
        ps = A["syn_diff"] / max(1e-9, A["syn_sites"]); pn = A["nonsyn_diff"] / max(1e-9, A["nonsyn_sites"])
        P(f"{sname}\t{ps:.5f}\t{pn:.5f}\t{pn / ps if ps else float('nan'):.3f}\t{A['intron_diff'] / max(1, A['intron_sites']):.5f}\t{A['UTR_diff'] / max(1, A['UTR_sites']):.5f}\t{A['flank_diff'] / max(1, A['flank_sites']):.5f}\t{A['syn_sites']:.0f}\t{A['nonsyn_sites']:.0f}")
    P(f"start codon changed: {cells['start_ch']}/{cells['start']} = {cells['start_ch'] / max(1, cells['start']):.4f} gene x haplotype cells (reference not ATG: {cells['ref_not_atg']} genes); "
      f"GT/AG changed: {cells['spl_ch']}/{cells['spl']} = {cells['spl_ch'] / max(1, cells['spl']):.4f} intron x haplotype cells ({cells['introns']} canonical introns, {cells['intr_noncanon']} non-canonical skipped)")

orf = {}; zea = {}
if a.models:
    f = open(a.models); h = f.readline().rstrip("\n").split("\t")
    for l in f:
        x = dict(zip(h, l.rstrip("\n").split("\t"))); orf[x["gene"]] = (x["clean"] == "1", x["orf_status"]); zea[x["gene"]] = x["zea_shared"]
section_e(genes, "all pilot genes", full_table=True)
if a.models:
    cl = [g for g in genes if orf[g][0] and orf[g][1] == "complete"]; nc = [g for g in genes if not (orf[g][0] and orf[g][1] == "complete")]
    section_e(cl, "clean models (clean CDS and orf_status complete)")
    section_e([g for g in cl if zea[g] == "1"], "clean models, zea_shared 1")
    section_e([g for g in cl if zea[g] == "0"], "clean models, zea_shared 0")
    section_e(nc, "non-clean models (orf_status repaired; all 1,001 CDS pass the clean definition)")

# ---------------------------------------------------------------- simple-repeat representations, pairwise route, all genes
ev = mu = ev2 = mu2 = 0
for g in genes:
    d = D[g]; R0 = d["R0"]
    haps = [(d["haps"][n].get("hapseq") or "", d["haps"][n]["blocks"], [(v[0] - R0,) + tuple(v[1:]) for v in d["haps"][n]["variants"]]) for n in names]
    e, m, _ = repeat_representations(d["ref"], haps); ev += e; mu += m
    ivr = [[(x - R0, y - R0) for x, y in d["haps"][n]["intervals"]] for n in names]
    e, m, _ = repeat_representations(d["ref"], haps, ivs=ivr); ev2 += e; mu2 += m
P(f"\nsimple-repeat indel events over all pilot genes (pairwise route, 27 haplotypes): {ev}; with > 1 representation: {mu} = {mu / max(1, ev):.4f}")
P(f"  counting only haplotypes whose window lies inside one aligned interval: {ev2} events; with > 1 representation: {mu2} = {mu2 / max(1, ev2):.4f}")

# ---------------------------------------------------------------- g. chr17_gene_781
g = "chr17_gene_781"
if g in D:
    P("\n== g. chr17_gene_781 ==")
    ann = GFF[g]; intr = ann["introns"][::-1] if ann["strand"] == "-" else ann["introns"]
    P(f"strand {ann['strand']}; introns in transcript order (1-based): " + "; ".join(f"{i + 1}: {s + 1}-{e}" for i, (s, e) in enumerate(intr)))
    d = D[g]; ins = []
    for n in names:
        for v in d["haps"][n]["variants"]:
            if v[3] == "INS" and v[4] >= 1000: ins.append((n, v[0] + 1, v[4], v[5]))
    for x in ins: P("   ", *x)
    P(f"haplotypes with an INS >= 1 kb: {len(ins)}; distinct positions {sorted({x[1] for x in ins})}; distinct hashes {len({x[3] for x in ins})}")
    rows = [r for r in sites if r[ix["gene"]] == g and r[ix["type"]] == "INS" and int(r[ix["length"]]) >= 1000]
    for r in rows: P("   sites.tsv row:", "\t".join(r[:13]))
OUT.close()
