#!/usr/bin/env python3
"""What did the diverged-block mask remove? Calls present in a run without the mask (-i 0) and absent from the same run
with the mask, classified by the mask windows recomputed from the unmasked alignment (same rule as regsnp -y 1).

    mask_classes.py --nomask PILOT_NOMASK --mask PILOT_MASK --genes pilot_genes.tsv --out FILE [--examples 5]

Old rule (regsnp default): a 100-bp reference window is masked when identity = '=' / ('=' + 'X' + small deleted bases +
small inserted bases) < 0.85 with >= 50 counted columns (indels >= 50 bp not counted). For a removed call at need start
p, the failing windows covering p are classified (first choices):
  (i)  every failing window has mismatch-only identity ('=' / ('=' + 'X')) >= 0.95 and holds an indel of >= 10 bp
  (ii) some failing window has mismatch-only identity < 0.90 (real substitution divergence)
  (iii) no failing window covers p (between-anchor gap rule, or the span of a dropped call)
  (iv) the rest
Calls the mask keeps are reported as kept_by_mask for comparison.\nTruth pairs: T020 gamete pairs, and each T007 gamete with its nearer parent copy (fewer differing calls per kb in the
unmasked run). A removed call of one member is "discordant" when the other member is aligned over its need span in the
unmasked run and lacks the call; "concordant" when it carries it.
"""
import argparse, collections, gzip, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import parse_cigar, need, refmap
ap = argparse.ArgumentParser()
for x in ("nomask", "mask", "genes", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--examples", type=int, default=5)
a = ap.parse_args()
genes = [l.strip() for l in open(a.genes)][1:]
T20 = ("Td-C062-T020", "C070-T020", "C076-T020"); T7 = ("C011-T007", "C023-T007", "C027-T007", "C050-T007"); COP = ("T007p-copy1", "T007p-copy2")
OUT = open(a.out, "w")
def P(*s):
    t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
def arrays(h, L):
    """Per region position: '=' count, 'X', small D/I counted bases, and indel >= 10 bp marks (from the blocks)."""
    eq = [0] * L; xx = [0] * L; den = [0] * L; big10 = [0] * L
    for rs, hs, cig in h["blocks"]:
        r = rs
        for n, op in parse_cigar(cig):
            if op in "=M":
                for k in range(n):
                    if 0 <= r + k < L: eq[r + k] = 1; den[r + k] = 1
                r += n
            elif op == "X":
                for k in range(n):
                    if 0 <= r + k < L: xx[r + k] = 1; den[r + k] = 1
                r += n
            elif op == "D":
                if n < 50:
                    for k in range(n):
                        if 0 <= r + k < L: den[r + k] = 1
                if n >= 10 and 0 <= r < L: big10[r] = 1
                r += n
            elif op == "I":
                if n < 50 and 0 <= r - 1 < L: den[r - 1] += n
                if n >= 10 and 0 <= r - 1 < L: big10[r - 1] = 1
    return eq, xx, den, big10
def cumsum(v):
    out = [0]
    for x in v: out.append(out[-1] + x)
    return out
def inter(A, B): return [(max(s, x), min(e, y)) for s, e in A for x, y in B if max(s, x) < min(e, y)]
def ndisc(hA, hB):
    J = inter(hA["intervals"], hB["intervals"]); L = sum(y - x for x, y in J)
    if L < 1000: return None
    A_ = {v[:3] for v in hA["variants"] if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)}; B_ = {v[:3] for v in hB["variants"] if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)}
    return len(A_ ^ B_) / L
C = collections.Counter(); ex = []
for g in genes:
    dn = pickle.load(gzip.open(os.path.join(a.nomask, "genes", g + ".pkl.gz"))); dm = pickle.load(gzip.open(os.path.join(a.mask, "genes", g + ".pkl.gz")))
    R0, R = dn["R0"], dn["ref"]; L = len(R)
    cls_of = {}
    for n, h in dn["haps"].items():
        if not h["blocks"]: continue
        mv = {v[:3] for v in dm["haps"][n]["variants"]}
        removed = [v for v in h["variants"] if v[:3] not in mv]
        if not removed: continue
        eq, xx, den, big10 = arrays(h, L); ce, cx, cd, cb = cumsum(eq), cumsum(xx), cumsum(den), cumsum(big10)
        for v in removed:
            p = need(v)[0] - R0
            fails = []
            for x in range(max(0, p - 99), min(p, L - 100) + 1):
                E = ce[x + 100] - ce[x]; D = cd[x + 100] - cd[x]
                if D >= 50 and E < 0.85 * D:
                    X = cx[x + 100] - cx[x]; mo = E / max(1, E + X); fails.append((mo, cb[x + 100] - cb[x] > 0))
            if not fails: k = "iii_no_failing_window"
            elif min(f[0] for f in fails) < 0.90: k = "ii_mismatch_divergence"
            elif all(f[0] >= 0.95 and f[1] for f in fails): k = "i_one_long_indel"
            else: k = "iv_rest"
            cls_of[(n, v[:3])] = k; C[(k, "removed")] += 1; C[(k, v[3] if v[3] == "SNP" else "indel")] += 1
    # truth pairs
    pairs = [(T20[i], T20[j]) for i in range(3) for j in range(i + 1, 3)]
    for gm in T7:
        best = None
        for c in COP:
            r = ndisc(dn["haps"][gm], dn["haps"][c])
            if r is not None and (best is None or r < best[0]): best = (r, c)
        if best: pairs.append((gm, best[1]))
    for A_, B_ in pairs:
        hA, hB = dn["haps"][A_], dn["haps"][B_]
        for X_, Y_, hx, hy in ((A_, B_, hA, hB), (B_, A_, hB, hA)):
            ys = {v[:3] for v in hy["variants"]}
            for v in hx["variants"]:
                k = cls_of.get((X_, v[:3]), "kept_by_mask")
                ns, ne = need(v)
                if not any(x <= ns and ne <= y for x, y in hy["intervals"]): continue
                if v[:3] in ys: C[(k, "pair_concordant")] += 1
                else:
                    C[(k, "pair_discordant")] += 1
                    if k == "i_one_long_indel" and len(ex) < a.examples and all(e[0] != g for e in ex): ex.append((g, X_, Y_, v))
P(f"no mask: {a.nomask}\nmask:    {a.mask}")
P("class\tcalls removed (SNP / indel)\tin truth pairs: discordant / concordant\tdiscordant share")
for k in ("i_one_long_indel", "ii_mismatch_divergence", "iii_no_failing_window", "iv_rest", "kept_by_mask"):
    d, cc = C[(k, "pair_discordant")], C[(k, "pair_concordant")]
    P(f"{k}\t{C[(k, 'removed')]} ({C[(k, 'SNP')]} / {C[(k, 'indel')]})\t{d} / {cc}\t{d / max(1, d + cc):.3f}")
# examples: reference-anchored view of both members and the reference, +-60 bp
def view(d, n, lo, hi):
    h = d["haps"][n]; m = refmap(h["blocks"]); R0 = d["R0"]; row = []; ins = []
    for r in range(lo, hi):
        rr = r - R0
        row.append(h["hapseq"][m[rr]] if rr in m else "-")
        if rr in m and rr + 1 in m and m[rr + 1] - m[rr] > 1: ins.append(f"+{m[rr + 1] - m[rr] - 1} bp after {r + 1}: {h['hapseq'][m[rr] + 1:m[rr + 1]][:40]}")
    return "".join(row), ins
for g, A_, B_, v in ex:
    dn = pickle.load(gzip.open(os.path.join(a.nomask, "genes", g + ".pkl.gz"))); R0 = dn["R0"]
    lo, hi = v[0] - 60, v[0] + 60
    P(f"\nexample {g}: {A_} has {v[:5]}, {B_} does not (no-mask run)")
    P(f"  ref {lo + 1:>11} {dn['ref'][lo - R0:hi - R0]}")
    for n in (A_, B_):
        s, ins = view(dn, n, lo, hi); P(f"  {n[:15]:>15} {s}")
        for x in ins: P(f"  {'':>15} {x}")
    near = lambda n: [w[:5] for w in dn["haps"][n]["variants"] if lo <= w[0] < hi]
    P(f"  calls {A_}: {near(A_)}"); P(f"  calls {B_}: {near(B_)}")
OUT.close()
