#!/usr/bin/env python3
"""Explain clustered discordant T007 genes (gamete vs nearer parent copy, >= 5 calls and > 1 per kb).

    clustered.py --in PILOT_DIR --genes pilot_genes.tsv --gff REF.gff --clusters clusters.tsv --cells cells.tsv \
        --assemblies assemblies_fasta.tsv --fai-dir FAI --out-dir DIR [--cap 30]

Per clustered gene (first choices), on the joint aligned interval of the gamete and both parent copies:
 (i) switch: informative positions = calls differing between copy1 and copy2; the gamete is scored against each
     copy at every informative position; best single breakpoint (A left / B right or B left / A right) leaves
     <= max(1, 10% of informative) mismatching positions with >= 2 informative positions on each side -> breakpoint
     between the last informative position of the left part and the first of the right part;
 (iii) low complexity: >= 80% of the discordant calls vs the nearer copy inside one 300-bp window whose reference is
     >= 25% simple repeat or has dinucleotide entropy < 3 bits;
 (ii) otherwise neither copy: the other k-mer clusters of the gene (coverage >= 0.3) in the gamete and in both
     copies are aligned (align_call.py on pseudo-haplotypes) and each alternative combination is scored; a combination
     with < 5 discordant calls or <= 1 per kb "matches".
"""
import argparse, collections, gzip, math, os, pickle, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import repeat_mask, allele_keys, need, read_assemblies
ap = argparse.ArgumentParser()
for x in ("in", "genes", "gff", "clusters", "cells", "assemblies", "fai-dir", "out-dir"): ap.add_argument("--" + x, required=True)
ap.add_argument("--cap", type=int, default=30); ap.add_argument("--threads", type=int, default=16)
a = ap.parse_args(); IN = a.__dict__["in"]
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
GAM = ("C011-T007", "C023-T007", "C027-T007", "C050-T007"); COP = ("T007p-copy1", "T007p-copy2")
os.makedirs(a.out_dir, exist_ok=True)
def inter(A, B): return [(max(s, s2), min(e, e2)) for s, e in A for s2, e2 in B if max(s, s2) < min(e, e2)]
def calls(h, J):
    vs = [v for v in h["variants"] if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)]
    return {k: v for k, v in allele_keys([vs])[0]}
def disc(hA, hB, minj=1000):
    J = inter(hA["intervals"], hB["intervals"]); L = sum(y - x for x, y in J)
    if L < minj: return None
    ka, kb = allele_keys([[v for v in hA["variants"] if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)],
                          [v for v in hB["variants"] if any(x <= need(v)[0] and need(v)[1] <= y for x, y in J)]])
    A = {k: v for k, v in ka}; B = {k: v for k, v in kb}
    return [A[k] for k in A.keys() - B.keys()] + [B[k] for k in B.keys() - A.keys()], L
def lowcomp(R):
    if not R: return False
    rep = sum(e - s for s, e in repeat_mask(R)) / len(R)
    c = collections.Counter(R[i:i + 2] for i in range(len(R) - 1)); n = sum(c.values())
    ent = -sum(v / n * math.log2(v / n) for v in c.values())
    return rep >= 0.25 or ent < 3.0

# 1. clustered genes
todo = []
for g in genes:
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz")))
    for gm in GAM:
        best = None
        for c in COP:
            r = disc(d["haps"][gm], d["haps"][c])
            if r and (best is None or len(r[0]) / r[1] < len(best[0][0]) / best[0][1]): best = (r, c)
        if best and len(best[0][0]) >= 5 and len(best[0][0]) / (best[0][1] / 1000) > 1: todo.append((g, gm, best[1], len(best[0][0]), best[0][1]))
print(f"clustered gene x gamete pairs: {len(todo)}", {gm: sum(t[1] == gm for t in todo) for gm in GAM})
todo = todo[:a.cap] if len(todo) > a.cap else todo

# 2. classify (i) / (iii); collect (ii)
out = []; need_alt = []
for g, gm, near, n, L in todo:
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz"))); R0, R = d["R0"], d["ref"]
    hg, h1, h2 = d["haps"][gm], d["haps"][COP[0]], d["haps"][COP[1]]
    J = inter(inter(hg["intervals"], h1["intervals"]), h2["intervals"])
    c1, c2, cg = calls(h1, J), calls(h2, J), calls(hg, J)
    info = sorted((min(v[0] for v in [x]), k) for k, x in list(c1.items()) + list(c2.items()) if (k in c1) != (k in c2))
    inf = []
    for p, k in info:
        inA = k in c1; gam_has = k in cg
        inf.append((p, gam_has == inA, gam_has == (k in c2)))     # (pos, gamete agrees with copy1, agrees with copy2)
    cat = None; detail = ""
    if len(inf) >= 4:
        bestc = None
        for i in range(2, len(inf) - 1):
            for lab, (x, y) in (("copy1|copy2", (1, 2)), ("copy2|copy1", (2, 1))):
                mm = sum(not t[x] for t in inf[:i]) + sum(not t[y] for t in inf[i:])
                if bestc is None or mm < bestc[0]: bestc = (mm, i, lab)
        mm, i, lab = bestc
        if mm <= max(1, 0.1 * len(inf)) and i >= 2 and len(inf) - i >= 2:
            cat = "i_switch"; detail = f"{lab} breakpoint {d['chrom']}:{inf[i - 1][0] + 1}-{inf[i][0] + 1} ({mm} of {len(inf)} informative positions off)"
    if cat is None:
        dd, _ = disc(hg, d["haps"][near]); pos = sorted(v[0] for v in dd)
        bestw = max(((sum(1 for q in pos if p <= q < p + 300), p) for p in pos), default=(0, 0))
        if bestw[0] >= 0.8 * len(pos) and lowcomp(R[bestw[1] - R0:bestw[1] - R0 + 300]):
            cat = "iii_low_complexity"; detail = f"{bestw[0]}/{len(pos)} calls in {d['chrom']}:{bestw[1] + 1}-{bestw[1] + 300}"
    if cat is None: cat = "ii_neither"; need_alt.append((g, gm, near))
    out.append([g, gm, near, n, L, cat, detail])

# 3. alternative clusters for (ii): align on pseudo-haplotypes
asm = dict(read_assemblies(a.assemblies)); REF = next(iter(asm))
CL = collections.defaultdict(list)
for l in open(a.clusters).readlines()[1:]:
    g, h, ctg, s, e, cv = l.rstrip("\n").split("\t"); CL[(g, h)].append((ctg, int(s), int(e), float(cv)))
cells = {}
for l in open(a.cells).readlines()[1:]:
    x = l.rstrip("\n").split("\t"); cells[(x[0], x[1])] = x
pseudo = {}; rows = []
for g, gm, near in need_alt:
    for h in (gm,) + COP:
        cur = cells.get((g, h)); cur_key = (cur[8], cur[9]) if cur else None
        alts = sorted([c for c in CL.get((g, h), []) if c[3] >= 0.3 and (c[0], str(c[1])) != cur_key], key=lambda c: -c[3])[:3]
        for k, c in enumerate(alts):
            nm = f"{h}@alt{k}"; pseudo[nm] = asm[h]
            rows.append([g, nm, f"{c[3]:.4f}", "0", "0", "0", "0", "0", c[0], str(c[1]), str(c[2])])
alt_res = {}
if rows:
    af = os.path.join(a.out_dir, "alt_assemblies.tsv"); cf = os.path.join(a.out_dir, "alt_cells.tsv"); gf = os.path.join(a.out_dir, "alt_genes.tsv")
    with open(af, "w") as o:
        o.write(f"{REF}\t{asm[REF]}\n"); [o.write(f"{k}\t{v}\n") for k, v in pseudo.items()]
    with open(cf, "w") as o:
        o.write("gene\tassembly\tcov_in_place\tcov_anywhere\tcapped\tuninformative_share\tn_kmers\tn_kmers_informative\tinplace_contig\tinplace_start\tinplace_end\n")
        [o.write("\t".join(r) + "\n") for r in rows]
    with open(gf, "w") as o: o.write("gene\n"); [o.write(g + "\n") for g in sorted({r[0] for r in rows})]
    for k in pseudo:   # pseudo names reuse the real FASTA's .fai
        src = os.path.join(a.fai_dir, k.split("@")[0] + ".fai")
        if not os.path.exists(pseudo[k] + ".fai") and os.path.exists(src) and not os.path.exists(os.path.join(a.fai_dir, k + ".fai")):
            os.symlink(src, os.path.join(a.fai_dir, k + ".fai"))
    here = os.path.dirname(os.path.abspath(__file__))
    subprocess.run([sys.executable, os.path.join(here, "align_call.py"), "--genes", gf, "--cells", cf, "--assemblies", af, "--fai-dir", a.fai_dir,
                    "--gff", a.gff, "--threads", str(a.threads), "--out", os.path.join(a.out_dir, "alt")], check=True, capture_output=True)
for o_ in out:
    g, gm, near, n, L, cat, detail = o_
    if cat != "ii_neither": continue
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz")))
    altp = os.path.join(a.out_dir, "alt", "genes", g + ".pkl.gz")
    A = pickle.load(gzip.open(altp))["haps"] if os.path.exists(altp) else {}
    cand = {h: [("chosen", d["haps"][h])] + [(k, A[k]) for k in A if k.split("@")[0] == h and A[k]["intervals"]] for h in (gm,) + COP}
    hits = []
    for lg, hgx in cand[gm]:
        for c in COP:
            for lc, hcx in cand[c]:
                if lg == "chosen" and lc == "chosen": continue
                r = disc(hgx, hcx)
                if r and (len(r[0]) < 5 or len(r[0]) / (r[1] / 1000) <= 1): hits.append(f"{gm}:{lg} vs {c}:{lc} {len(r[0])} calls/{r[1]} bp")
    o_[6] = ("other cluster matches: " + "; ".join(hits[:2])) if hits else f"no alternative cluster matches ({sum(len(v) - 1 for v in cand.values())} alternatives aligned)"
# nearest haplotype of the whole panel for the unexplained (ii) cases: an F1 phasing switch shows as the sibling
for o_ in out:
    g, gm, near, n, L, cat, detail = o_
    if cat != "ii_neither" or detail.startswith("other"): continue
    d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz"))); sc = []
    for h, hh in d["haps"].items():
        if h == gm: continue
        r = disc(d["haps"][gm], hh)
        if r: sc.append((len(r[0]) / (r[1] / 1000), len(r[0]), h))
    sc.sort(); sib = gm.split("-")[0]
    top = sc[0] if sc else None
    if top:
        o_[6] += f"; nearest haplotype {top[2]} ({top[1]} calls, {top[0]:.2f}/kb)"
        if top[2].startswith(sib + "-") and top[0] <= 1: o_[5] = "ii_f1_sibling"
with open(os.path.join(a.out_dir, "clustered.tsv"), "w") as o:
    o.write("gene\tgamete\tnearer_copy\tdiscordant\tjoint_bp\tcategory\tdetail\n")
    for r in out: o.write("\t".join(map(str, r)) + "\n")
cnt = collections.Counter(r[5] for r in out); print(dict(cnt))
print("(ii) with an alternative cluster that matches:", sum(1 for r in out if r[5].startswith("ii") and r[6].startswith("other")))
print("nearest haplotypes of the remaining (ii):", collections.Counter(r[6].split("nearest haplotype ")[1].split(" ")[0] for r in out if "nearest haplotype" in r[6]))
for c in ("i_switch", "ii_f1_sibling", "ii_neither", "iii_low_complexity"):
    for r in [r for r in out if r[5] == c][:3]: print(f"  {c}: {r[0]} {r[1]} vs {r[2]}: {r[3]} calls / {r[4]} bp; {r[6]}")
