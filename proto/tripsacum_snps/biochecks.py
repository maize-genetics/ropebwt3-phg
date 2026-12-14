#!/usr/bin/env python3
"""Biological acceptance checks on a merged run (sites.tsv, geno.npz, per-gene pickles):
 1 transposon marks at large events (TSD, TIR, LTR, canonical termini) against shifted-breakpoint and random-position
   backgrounds;
 2 replication slippage at indels in simple repeats (whole units, units gained/lost, rate per tract by tract length);
 3 SNP spectrum by context (CpG / CHG / CHH C>T, other types), Ts/Tv by region class, minor allele taken as derived.

    biochecks.py --in RUN_DIR --genes genes.tsv --gff REF.gff --out RUN_DIR/biochecks.txt [--meth DIR]

Cut-offs (first choices): events 100 bp - 20 kb (>20 kb reported apart); TSD = direct repeat 2-12 bp, the duplicated
copy found at offset L (event length) from the first, start allowed within -k-5..+5 of the left breakpoint (left
alignment slides the event over the repeat); TIR = >= 10 bp reverse-complement match between the ends (<= 1 mismatch in
10, or <= 2 in 15) with each end offset 0..12; LTR = >= 2 of 4 non-overlapping 25-mers of the first 100 bp (offset 0
or the TSD length) found exactly in the last half; termini tallies TG..CA, CACTA..TAGTG, TA..TA at offsets 0 / TSD.
Background: 10 shifts of both breakpoints by +-20..200 bp in the same context; 1 random position in the region.
Plants: Florida a+b, the three T020 gametes, Pete2 hap1+2, T007 copies + 4 gametes, 3 T066p gametes; others alone.
Doubtful: <INS> >= 10 kb in a cell aligned in segments (Python) or partly aligned (C).
Slippage tracts: period 1-4 bp, >= 5 units (mono) or >= 4 (di-tetra), in the reference or in the haplotype.
Spectrum: segregating SNP sites over the 24 full assemblies per reference site with >= 2 of them aligned; contexts on
the reference, strand collapsed to the C/T base; 4-fold degenerate = third codon position where all four bases code the
same amino acid (reference codon).
"""
import argparse, collections, gzip, os, pickle, random, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_gff, revcomp, T066, ONE_PER_PLANT, REF, cds_positions, CODON
ap = argparse.ArgumentParser()
for x in ("in", "genes", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--meth", default="", help="directory of unmethylated region .npz files; the methylation section is skipped without it")
ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args(); IN = a.__dict__["in"]; random.seed(a.seed)
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
GFF = read_gff(a.gff, set(genes))
Z = np.load(os.path.join(IN, "geno.npz")); GN = Z["geno"]; NAMES = list(Z["names"]); NI = {n: i for i, n in enumerate(NAMES)}
def plant(n):
    if n.startswith("Td-FL"): return "FL"
    if n.endswith("T020"): return "T020"
    if n.startswith("Td-Pete2"): return "Pete2"
    if n.startswith("T007p") or n.endswith("-T007"): return "T007"
    if n.startswith("T066p"): return "T066"
    return n
PL = [plant(n) for n in NAMES]
FULL = [NI[n] for n in NAMES if n not in T066]; OPP = [NI[n] for n in ONE_PER_PLANT]
OUT = open(a.out, "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
sites_by_gene = collections.defaultdict(list)
f = open(os.path.join(IN, "sites.tsv")); hd = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(hd)}
for l in f:
    x = l.rstrip("\n").split("\t"); sites_by_gene[x[ix["gene"]]].append(x)

# ---------------------------------------------------------------- 1. transposon marks
def mism(x, y): return sum(1 for p, q in zip(x, y) if p != q)
def tsd(h, b, L):
    """Longest direct repeat k (2..12) with copies at p and p+L, p in [b-k-5, b+5]; h: context, element at [b, b+L)."""
    for k in range(12, 1, -1):
        for p in range(max(0, b - k - 5), b + 6):
            if p + L + k <= len(h) and h[p:p + k] == h[p + L:p + L + k] and "N" not in h[p:p + k]: return k
    return 0
def tir(S):
    L = len(S)
    if L < 40: return False
    for o1 in range(0, 13):
        for o2 in range(0, 13):
            x = S[o1:o1 + 15]; y = revcomp(S[L - o2 - 15:L - o2])
            if mism(x[:10], y[:10]) <= 1 or mism(x, y) <= 2: return True
    return False
def ltr(S, k):
    L = len(S)
    if L < 400: return False
    tail = S[L // 2:]
    for o in {0, k}:
        km = [S[o + 25 * i:o + 25 * (i + 1)] for i in range(4)]
        if sum(1 for q in km if "N" not in q and q in tail) >= 2: return True
    return False
def termini(S, k):
    out = set()
    for o1 in {0, k}:
        for o2 in {0, k}:
            s, e = S[o1:], S[:len(S) - o2] if o2 else S
            if s.startswith("TG") and e.endswith("CA"): out.add("TG..CA")
            if s.startswith("CACTA") and e.endswith("TAGTG"): out.add("CACTA..TAGTG")
            if s.startswith("TA") and e.endswith("TA"): out.add("TA..TA")
    return out
def marks(h, b, L):
    S = h[b:b + L]; k = tsd(h, b, L)
    return dict(tsd=k, tir=tir(S), ltr=ltr(S, k), term=termini(S, k))
def sizeclass(L): return "100-500" if L < 500 else "500-2k" if L < 2000 else "2k-20k" if L <= 20000 else ">20k"
EV = []          # per event: dict(size, shared, doubtful, type, obs marks, bg shifted marks list, bg random marks)
# ---------------------------------------------------------------- 2. slippage
def tract(s, i, p):
    """Length of the period-p run starting at i in s."""
    j = i + p
    while j < len(s) and s[j] == s[j - p]: j += 1
    return j - i
TH = {1: 5, 2: 4, 3: 4, 4: 4}
SL = collections.Counter(); UNITS = collections.Counter(); RATE = collections.Counter()
# ---------------------------------------------------------------- 3. spectrum
SPEC = collections.Counter(); DEN = collections.Counter(); TSTV = collections.Counter(); POL = collections.Counter()
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
def ctx_class(R, q):
    """Context class of reference position q (strand collapsed to C/T): CpG, CHG, CHH for C/G; 'T' for A/T."""
    b = R[q]
    if b in "AT": return "T"
    if b == "C":
        n1 = R[q + 1] if q + 1 < len(R) else "N"; n2 = R[q + 2] if q + 2 < len(R) else "N"
        return "CpG" if n1 == "G" else "CHG" if n2 == "G" else "CHH"
    if b == "G":
        p1 = R[q - 1] if q >= 1 else "N"; p2 = R[q - 2] if q >= 2 else "N"
        return "CpG" if p1 == "C" else "CHG" if p2 == "C" else "CHH"
    return None
def subtype(r, x):
    if r in "GA": r, x = COMP[r], COMP.get(x, "N")
    return f"{r}>{x}"
TS = {"C>T", "T>C"}

for gi, g in enumerate(genes):
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz"))); R0, R = d["R0"], d["ref"]; L_ = len(R); ann = GFF[g]
    rows = sites_by_gene.get(g, [])
    # coverage over the 24 full assemblies (has base: aligned and not deleted)
    cov = np.zeros(L_, np.int16); covo = np.zeros(L_, np.int16)
    for j, n in enumerate(NAMES):
        h = d["haps"][n]; arr = np.zeros(L_, bool)
        for s, e in h["intervals"]: arr[s - R0:e - R0] = True
        for v in h["variants"]:
            if v[3] in ("del", "DEL"): arr[max(0, v[0] + 1 - R0):max(0, v[0] + 1 + v[4] - R0)] = False
        if j in FULL: cov += arr
        if j in OPP: covo += arr
    # region class per position and 4-fold sites
    cls = np.full(L_, "flank", dtype=object); cls[max(0, ann["start0"] - R0):max(0, ann["end"] - R0)] = "intron"
    for k in ("utr5", "utr3"):
        for s, e in ann[k]: cls[max(0, s - R0):max(0, e - R0)] = "UTR"
    for s, e in ann["cds"]: cls[max(0, s - R0):max(0, e - R0)] = "CDS_other"
    cp = [q - R0 for q in cds_positions(ann)]
    for i in range(0, len(cp) - len(cp) % 3, 3):
        cod = "".join(R[q] if ann["strand"] == "+" else COMP.get(R[q], "N") for q in cp[i:i + 3])
        if all(CODON.get(cod[:2] + b) == CODON.get(cod) and CODON.get(cod) not in (None, "*") for b in "ACGT"): cls[cp[i + 2]] = "CDS_4fold"
    for q in range(1, L_ - 1):
        if cov[q] < 2: continue
        c = ctx_class(R, q)
        if c: DEN[c] += 1
        if R[q] in "ACGT": TSTV[("sites", cls[q])] += 1
    # ---- SNP spectrum
    for x in rows:
        sid = int(x[ix["site"]]); ty = x[ix["type"]]; pos = int(x[ix["pos"]]) - 1; q = pos - R0
        col = GN[sid]
        if ty == "SNP" and 1 <= q < L_ - 1 and cov[q] >= 2:
            if not any(col[j] == 1 for j in FULL): continue
            st = subtype(x[ix["ref"]], x[ix["alt"]]); c = ctx_class(R, q)
            if st[0] == "C": SPEC[(st, c)] += 1
            else: SPEC[(st, "T")] += 1
            TSTV[("ts" if st in TS else "tv", cls[q])] += 1
            # minor allele as derived, one-per-plant set
            al = [col[j] for j in OPP if col[j] in (0, 1)]
            if len(al) >= 2:
                f1 = sum(al) / len(al)
                st2 = st if f1 <= 0.5 else subtype(x[ix["alt"]], x[ix["ref"]])
                POL[(st2, c if st2[0] == "C" else "T")] += 1
    # ---- slippage and TE marks need per-haplotype sequences: first carrier
    car_of = {}
    for x in rows:
        ty = x[ix["type"]]
        if ty in ("del", "ins", "DEL", "INS"): car_of[int(x[ix["site"]])] = [j for j in range(len(NAMES)) if GN[int(x[ix["site"]]), j] == 1]
    tracts = []      # reference tracts in this region: (start, end, period, units)
    q = 0
    while q < L_ - 1:
        best = None
        for p in (1, 2, 3, 4):
            t = tract(R, q, p); u = t // p
            if u >= TH[p] and (p == 1 or len(set(R[q:q + p])) > 1) and (best is None or t > best[1] - best[0]): best = (q, q + u * p, p, u)
        if best: tracts.append(best); q = best[1]
        else: q += 1
    tstart = [t[0] for t in tracts]
    ev_in_tract = collections.Counter()
    for x in rows:
        ty = x[ix["type"]]; sid = int(x[ix["site"]])
        if ty not in ("del", "ins"): continue
        pos = int(x[ix["pos"]]) - 1; aq = pos - R0 + 1           # first affected base / insertion boundary
        X = x[ix["ref"]][1:] if ty == "del" else x[ix["alt"]][1:]; Lx = len(X)
        hit = None
        for p in (1, 2, 3, 4):
            if aq < 0 or aq >= L_: break
            tr = tract(R, aq, p); ur = tr // p
            hs = (X + R[aq:aq + 200]) if ty == "ins" else R[aq + Lx:aq + Lx + 200]
            th = tract(hs, 0, p); uh = th // p
            ok_r = ur >= TH[p] and (p == 1 or len(set(R[aq:aq + p])) > 1); ok_h = uh >= TH[p] and (p == 1 or len(set(hs[:p])) > 1)
            if ok_r or ok_h: hit = (p, ur); break
        if not hit: continue
        p, ur = hit; motif_cls = {1: "mono", 2: "di", 3: "tri", 4: "tetra"}[p]
        car = car_of.get(sid, []); npl = len({PL[j] for j in car}); grp = "shared>=2plants" if npl >= 2 else "private" if len(car) == 1 else "1plant"
        whole = Lx % p == 0 and X == (R[aq:aq + p] * (Lx // p) if ty == "del" else (X[:p] * (Lx // p)))
        n_units = (Lx // p) * (1 if ty == "ins" else -1) if Lx % p == 0 else None
        for gp in ("all", grp):
            SL[(motif_cls, gp, "n")] += 1; SL[(motif_cls, gp, "whole")] += whole
            if n_units is not None:
                UNITS[(motif_cls, gp, max(-4, min(4, n_units)))] += 1
            SL[(motif_cls, gp, "expansion" if ty == "ins" else "contraction")] += 1
        i = max(0, __import__("bisect").bisect_right(tstart, aq) - 1)
        if tracts and tracts[i][0] <= aq <= tracts[i][1] and tracts[i][2] == p: ev_in_tract[i] += len(car)
    for i, (s, e, p, u) in enumerate(tracts):
        nd = int(min(cov[max(0, s - 1)], cov[min(L_ - 1, e)]))
        if nd < 2: continue
        ub = min(u, 15 if p == 1 else 12)
        mc = {1: "mono", 2: "di", 3: "tri", 4: "tetra"}[p]
        RATE[(mc, ub, "cells")] += nd; RATE[(mc, ub, "events")] += min(ev_in_tract.get(i, 0), nd)
    # ---- TE marks
    for x in rows:
        ty = x[ix["type"]]
        if ty not in ("INS", "DEL"): continue
        Lx = int(x[ix["length"]])
        if Lx < 100: continue
        sid = int(x[ix["site"]]); car = car_of.get(sid, [])
        if not car: continue
        pos = int(x[ix["pos"]]) - 1; b0 = pos - R0 + 1
        npl = len({PL[j] for j in car})
        if ty == "DEL":
            if b0 - 300 < 0 or b0 + Lx + 300 > L_: continue
            h = R[b0 - 300:b0 + Lx + 300]; S_len = Lx; hh = d["haps"][NAMES[car[0]]]; doubt = False
        else:
            hh = d["haps"][NAMES[car[0]]]
            vs = [v for v in hh["variants"] if v[3] == "INS" and v[0] == pos]
            if not vs or not vs[0][6] or b0 - 300 < 0 or b0 + 300 > L_: continue
            S = vs[0][6]; S_len = len(S)
            h = R[b0 - 300:b0] + S + R[b0:b0 + 300]
            doubt = S_len >= 10000 and (hh.get("mode") in ("segments", "partial") or hh.get("status") == "partial")
        if S_len > 60000: continue
        obs = marks(h, 300, S_len)
        bg = []
        for _ in range(10):
            dlt = random.choice([-1, 1]) * random.randint(20, 200)
            if 0 <= 300 + dlt and 300 + dlt + S_len + 20 <= len(h): bg.append(marks(h, 300 + dlt, S_len))
        rnd = None
        if L_ > S_len + 700:
            r0 = random.randint(300, L_ - S_len - 300); rnd = marks(R, r0, S_len)
        EV.append(dict(size=sizeclass(S_len), shared=npl >= 2, doubt=doubt, type=ty, obs=obs, bg=bg, rnd=rnd))
    if gi % 2000 == 0: print(f"  {gi} genes", file=sys.stderr, flush=True)

# ---------------------------------------------------------------- report
P(f"run: {IN}; genes {len(genes)}")
P("\n== 1. transposon marks at large events (guess: TSD at >= half of 100 bp-20 kb events, < 10% with shifted breakpoints) ==")
def share(evs, key, which):
    vals = []
    for e in evs:
        ms = [e["obs"]] if which == "obs" else e["bg"] if which == "shift" else ([e["rnd"]] if e["rnd"] else [])
        for m in ms:
            vals.append(m["tsd"] >= 2 if key == "tsd" else m["tsd"] >= 4 if key == "tsd4" else m[key] if key in ("tir", "ltr") else bool(m["term"]) if key == "term"
                        else (m["tsd"] >= 4 or m["tir"] or m["ltr"]))
    return (sum(vals) / len(vals), len(vals)) if vals else (float("nan"), 0)
P("group\tevents\tTSD>=2 obs/shift/random\tTSD>=4 obs/shift/random\tTIR obs/shift\tLTR obs/shift\ttermini obs/shift\tany(TSD>=4|TIR|LTR) obs/shift/random")
groups = [("all 100bp-20kb", [e for e in EV if e["size"] != ">20k"])] + [(f"size {s}", [e for e in EV if e["size"] == s]) for s in ("100-500", "500-2k", "2k-20k", ">20k")] + \
         [("DEL (insertion in reference)", [e for e in EV if e["type"] == "DEL" and e["size"] != ">20k"]), ("INS", [e for e in EV if e["type"] == "INS" and e["size"] != ">20k"]),
          ("shared >= 2 plants", [e for e in EV if e["shared"] and e["size"] != ">20k"]), ("private / 1 plant", [e for e in EV if not e["shared"] and e["size"] != ">20k"]),
          ("doubtful INS >= 10 kb (segments/partial)", [e for e in EV if e["doubt"]]), ("other INS >= 10 kb", [e for e in EV if e["type"] == "INS" and not e["doubt"] and e["size"] in ("2k-20k", ">20k")])]
for lab, evs in groups:
    r = lambda k, w: share(evs, k, w)[0]
    P(f"{lab}\t{len(evs)}\t{r('tsd','obs'):.3f}/{r('tsd','shift'):.3f}/{r('tsd','rnd'):.3f}\t{r('tsd4','obs'):.3f}/{r('tsd4','shift'):.3f}/{r('tsd4','rnd'):.3f}\t"
      f"{r('tir','obs'):.3f}/{r('tir','shift'):.3f}\t{r('ltr','obs'):.3f}/{r('ltr','shift'):.3f}\t{r('term','obs'):.3f}/{r('term','shift'):.3f}\t{r('any','obs'):.3f}/{r('any','shift'):.3f}/{r('any','rnd'):.3f}")
ev1 = [e for e in EV if e["size"] != ">20k"]
dist = collections.Counter(e["obs"]["tsd"] for e in ev1); bgd = collections.Counter(m["tsd"] for e in ev1 for m in e["bg"]); nb = sum(bgd.values())
P("TSD length distribution, 100 bp-20 kb (observed share / shifted-breakpoint share): " + ", ".join(f"{k}: {dist[k] / max(1, len(ev1)):.3f}/{bgd[k] / max(1, nb):.3f}" for k in range(0, 13)))
tc = collections.Counter(t for e in ev1 for t in e["obs"]["term"]); tb = collections.Counter(t for e in ev1 for m in e["bg"] for t in m["term"])
P("termini tallies (observed share / shifted share): " + ", ".join(f"{k}: {tc[k] / max(1, len(ev1)):.3f}/{tb[k] / max(1, nb):.3f}" for k in ("TG..CA", "CACTA..TAGTG", "TA..TA")))

P("\n== 2. replication slippage at simple-repeat indels (guesses: >= 95% whole units in di and tri; one-unit changes >= 60%; rate rises with tract length) ==")
P("motif\tgroup\tindels\twhole units\texpansions\tcontractions\tunits gained/lost: -4(<=)..+4(>=) share")
for mc in ("mono", "di", "tri", "tetra"):
    for gp in ("all", "shared>=2plants", "1plant", "private"):
        n = SL[(mc, gp, "n")]
        if not n: continue
        u = [UNITS[(mc, gp, k)] for k in range(-4, 5)]; nu = max(1, sum(u))
        P(f"{mc}\t{gp}\t{n}\t{SL[(mc, gp, 'whole')] / n:.3f}\t{SL[(mc, gp, 'expansion')]}\t{SL[(mc, gp, 'contraction')]}\t" + " ".join(f"{k:+d}:{u[k + 4] / nu:.3f}" for k in range(-4, 5) if k))
    u = [UNITS[(mc, "all", k)] for k in (-1, 1)]; nu = sum(UNITS[(mc, "all", k)] for k in range(-4, 5) if k)
    P(f"  {mc}: one-unit changes {sum(u) / max(1, nu):.3f} of whole-unit indels")
P("event rate per tract x haplotype with data (24 full), by reference tract length in units:")
for mc in ("mono", "di", "tri", "tetra"):
    ks = sorted({k[1] for k in RATE if k[0] == mc})
    P(f"  {mc}: " + ", ".join(f"{u}{'+' if u == (15 if mc == 'mono' else 12) else ''}u {RATE[(mc, u, 'events')] / max(1, RATE[(mc, u, 'cells')]):.4f} (n={RATE[(mc, u, 'cells')]})" for u in ks))

P("\n== 3. SNP spectrum (guesses: CpG transition rate >= 5x other C/G sites; Ts/Tv about 2 or more) ==")
P("segregating SNP sites (24 full) per available reference site with >= 2 of them aligned; strand collapsed")
P("type\tCpG\tCHG\tCHH\tA/T sites")
for st in ("C>T", "C>A", "C>G"):
    P(f"{st}\t" + "\t".join(f"{SPEC[(st, c)] / max(1, DEN[c]):.5f}" for c in ("CpG", "CHG", "CHH")) + "\t")
for st in ("T>C", "T>A", "T>G"):
    P(f"{st}\t\t\t\t{SPEC[(st, 'T')] / max(1, DEN['T']):.5f}")
cpg = SPEC[("C>T", "CpG")] / max(1, DEN["CpG"]); oth = (SPEC[("C>T", "CHG")] + SPEC[("C>T", "CHH")]) / max(1, DEN["CHG"] + DEN["CHH"])
P(f"C>T at CpG / at other C (CHG+CHH): {cpg / max(1e-12, oth):.2f}x  (CHG alone {SPEC[('C>T', 'CpG')] / max(1, DEN['CpG']) / max(1e-12, SPEC[('C>T', 'CHG')] / max(1, DEN['CHG'])):.2f}x of CHG)")
P(f"available sites: CpG {DEN['CpG']}, CHG {DEN['CHG']}, CHH {DEN['CHH']}, A/T {DEN['T']}")
P("Ts/Tv by region class: " + ", ".join(f"{c} {TSTV[('ts', c)] / max(1, TSTV[('tv', c)]):.2f} (Ts {TSTV[('ts', c)]}, Tv {TSTV[('tv', c)]})" for c in ("CDS_4fold", "CDS_other", "UTR", "intron", "flank")))
tot_ts = sum(v for k, v in TSTV.items() if k[0] == "ts"); tot_tv = sum(v for k, v in TSTV.items() if k[0] == "tv")
P(f"Ts/Tv overall {tot_ts / max(1, tot_tv):.2f}")
P("minor allele taken as derived (one-per-plant set, sites with >= 2 of them called): " + ", ".join(f"{st}@{c} {POL[(st, c)]}" for st, c in
  [("C>T", "CpG"), ("C>T", "CHG"), ("C>T", "CHH"), ("C>A", "CpG"), ("C>G", "CpG"), ("C>A", "CHH"), ("C>G", "CHH"), ("T>C", "T"), ("T>A", "T"), ("T>G", "T")]))
pc = POL[("C>T", "CpG")] / max(1, DEN["CpG"]); po = (POL[("C>T", "CHG")] + POL[("C>T", "CHH")]) / max(1, DEN["CHG"] + DEN["CHH"])
P(f"  polarised C>T at CpG / at other C: {pc / max(1e-12, po):.2f}x")
meth_ok = os.path.isdir(os.path.join(a.meth)) and any(f.endswith(".npz") and not f.startswith("t.") for r, ds, fs in os.walk(a.meth) for f in fs)
P(f"methylation split: {'table found but not used (not implemented here)' if meth_ok else 'skipped: no per-CpG methylation table of C009 yet (only cns/umr/cpg_test/t.*.npz, a test with ~3,000 CpGs of coverage >= 5 on chr17)'}")
OUT.close()
