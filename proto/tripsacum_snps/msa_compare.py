#!/usr/bin/env python3
"""MSA route vs pairwise WFA route on the same extracted sequences.

    msa_compare.py --in PILOT_DIR --genes msa_genes.tsv --assemblies assemblies_fasta.tsv --threads 16 --out MSA_DIR

Per gene: mafft (--auto, 1 thread per gene, genes in parallel) on the reference region plus, for every haplotype the
pairwise route aligned, the haplotype window between its first and last aligned base (the same sequence WFA saw).
Calls from the MSA: the haplotype row against the reference row, columns where both are gaps dropped; terminal columns
up to the first / after the last column where both rows have a base are not aligned; then the same variant caller
(left normalisation, >= 50 bp symbolic) as the pairwise route. Comparison restricted to the intersection of both routes'
aligned intervals per haplotype. Output: msa_compare.tsv (per gene x haplotype) and msa_summary.txt.
"""
import argparse, collections, gzip, os, pickle, subprocess, sys, tempfile, time, bisect
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (read_assemblies, call_variants, joint_table, allele_keys, repeat_representations, repeat_mask,
                    n_positions, subtract_positions, need, parse_cigar)

ap = argparse.ArgumentParser()
for x in ("in", "genes", "assemblies", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--threads", type=int, default=16); ap.add_argument("--mafft", default="mafft"); ap.add_argument("--norm", choices=("hap", "ref"), default="hap")
a = ap.parse_args()
names = [n for n, f in read_assemblies(a.assemblies)]
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]

def block_span(blocks):
    r0, h0 = blocks[0][0], blocks[0][1]; r, h = blocks[-1][0], blocks[-1][1]
    for n, op in parse_cigar(blocks[-1][2]):
        if op in "=XMD": r += n
        if op in "=XMI": h += n
    return r0, r, h0, h

def cols_to_blocks(rrow, hrow):
    """Pairwise blocks (rs, hs, cigar) from two MSA rows; terminal unaligned columns trimmed."""
    cols = [(x, y) for x, y in zip(rrow, hrow) if not (x == "-" and y == "-")]
    both = [i for i, (x, y) in enumerate(cols) if x != "-" and y != "-"]
    if not both: return [], 0
    i0, i1 = both[0], both[-1]
    r = sum(1 for x, y in cols[:i0] if x != "-"); h = sum(1 for x, y in cols[:i0] if y != "-")
    ops = []
    for x, y in cols[i0:i1 + 1]:
        op = "I" if x == "-" else "D" if y == "-" else ("=" if x == y else "X")
        if ops and ops[-1][1] == op: ops[-1][0] += 1
        else: ops.append([1, op])
    return [(r, h, "".join(f"{n}{op}" for n, op in ops))], h

def do_gene(g):
    d = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz")))
    R, R0 = d["ref"], d["R0"]; seqs = {"REF": R}; sub = {}
    for n in names:
        h = d["haps"].get(n)
        if not h or not h["blocks"]: continue
        r0, r1, h0, h1 = block_span(h["blocks"]); seqs[n] = h["hapseq"][h0:h1]; sub[n] = h0
    t0 = time.time()
    with tempfile.TemporaryDirectory(dir=a.out) as td:
        fa = os.path.join(td, "in.fa")
        with open(fa, "w") as o:
            for k, s in seqs.items(): o.write(f">{k}\n{s}\n")
        p = subprocess.run([a.mafft, "--auto", "--thread", "1", "--quiet", fa], capture_output=True, text=True)
    tm = time.time() - t0
    if p.returncode != 0: return g, None, tm, p.stderr[-300:]
    aln = {}; cur = None
    for l in p.stdout.splitlines():
        if l.startswith(">"): cur = l[1:].strip(); aln[cur] = []
        else: aln[cur].append(l.strip().upper())
    aln = {k: "".join(v) for k, v in aln.items()}
    out = {"gene": g, "R0": R0, "ref": R, "pair": {}, "msa": {}}
    for n in names:
        h = d["haps"].get(n)
        if n not in aln:
            out["pair"][n] = ([], [], None, []); out["msa"][n] = ([], [], None, []); continue
        out["pair"][n] = (h["variants"], h["intervals"], h["hapseq"], h["blocks"])
        Hs = seqs[n]; blocks, _ = cols_to_blocks(aln["REF"], aln[n])
        ivs = []
        if blocks:
            r0, r1, _, _ = block_span(blocks); ivs = [(r0, r1)]
        bound = lambda r: ivs[0][0]
        var = call_variants(R, Hs, blocks, bound, a.norm) if blocks else []
        npos = n_positions(R, Hs, blocks) if blocks else []
        if npos:
            ns = set(npos)
            var = [v for v in var if "N" not in v[1] + v[2] + v[6] and not any(q in ns for q in range(v[0], v[0] + len(v[1]) + 1))]
            ivs = subtract_positions(ivs, npos)
        out["msa"][n] = ([(R0 + v[0],) + tuple(v[1:]) for v in var], [(R0 + s, R0 + e) for s, e in ivs], Hs, blocks)
    return g, out, tm, ""

def clip(vars_, ivs):
    return [v for v in vars_ if any(s <= need(v)[0] and need(v)[1] <= e for s, e in ivs)]

def inter(A, B):
    out = []
    for s, e in A:
        for s2, e2 in B:
            x, y = max(s, s2), min(e, e2)
            if x < y: out.append((x, y))
    return out

if __name__ == "__main__":
    os.makedirs(a.out, exist_ok=True)
    T0 = time.time(); res = []; fails = []
    with Pool(a.threads) as pool:
        for g, out, tm, err in pool.imap_unordered(do_gene, genes):
            if out is None: fails.append((g, err)); continue
            res.append((g, out, tm))
    wall = time.time() - T0
    S = collections.Counter(); per = open(os.path.join(a.out, "msa_compare.tsv"), "w")
    per.write("gene\tassembly\tjoint_bp\tpair_vars\tmsa_vars\tshared\tpair_only\tmsa_only\tpair_only_in_repeat\tmsa_only_in_repeat\n")
    rep_counts = collections.Counter()
    for g, out, tm in res:
        R0, R = out["R0"], out["ref"]; S["mafft_s"] += tm; S["genes"] += 1
        rep = repeat_mask(R); rs = [s for s, e in rep]
        def in_rep(v):
            s, e = need(v); s -= R0; e -= R0; i = bisect.bisect_right(rs, e) - 1
            return i >= 0 and rep[i][1] >= s
        jv = {"pair": [], "msa": []}; jiv = []
        for n in names:
            pv, piv, _, _ = out["pair"][n]; mv, miv, _, _ = out["msa"][n]
            J = inter(piv, miv); jiv.append(J)
            P = clip(pv, J); M = clip(mv, J); jv["pair"].append(P); jv["msa"].append(M)
            kp = {k for k, v in allele_keys([P])[0]}; km = {k for k, v in allele_keys([M])[0]}
            pr = {k: v for k, v in allele_keys([P])[0]}; mr = {k: v for k, v in allele_keys([M])[0]}
            po = kp - km; mo = km - kp
            per.write(f"{g}\t{n}\t{sum(e - s for s, e in J)}\t{len(kp)}\t{len(km)}\t{len(kp & km)}\t{len(po)}\t{len(mo)}\t"
                      f"{sum(in_rep(pr[k]) for k in po)}\t{sum(in_rep(mr[k]) for k in mo)}\n")
            S["joint_bp"] += sum(e - s for s, e in J); S["shared_calls"] += len(kp & km); S["pair_only_calls"] += len(po); S["msa_only_calls"] += len(mo)
            for k in po: S["pair_only_" + ("snp" if k[0] == "SNP" else "indel") + ("_rep" if in_rep(pr[k]) else "_norep")] += 1
            for k in mo: S["msa_only_" + ("snp" if k[0] == "SNP" else "indel") + ("_rep" if in_rep(mr[k]) else "_norep")] += 1
        # joint tables per route on the common aligned intervals; concordance at shared sites
        kp, ap_, Gp, _ = joint_table(jv["pair"], jiv); km, am, Gm, _ = joint_table(jv["msa"], jiv)
        ip = {k: i for i, k in enumerate(kp)}; im = {k: i for i, k in enumerate(km)}
        sh = [k for k in kp if k in im]; S["sites_pair"] += len(kp); S["sites_msa"] += len(km); S["sites_shared"] += len(sh)
        for k in sh:
            x = Gp[ip[k]]; y = Gm[im[k]]; ok = (x != -1) & (y != -1)
            S["cells"] += int(ok.sum()); S["cells_conc"] += int((x[ok] == y[ok]).sum())
            if k[0] == "SNP": S["cells_snp"] += int(ok.sum()); S["cells_snp_conc"] += int((x[ok] == y[ok]).sum())
        # repeat representations, per route (region coordinates)
        for route in ("pair", "msa"):
            haps = []
            for j, n in enumerate(names):
                v, iv, Hs, blocks = out[route][n]
                if Hs is None: haps.append(("", [], [])); continue
                vv = [(x[0] - R0,) + tuple(x[1:]) for x in jv[route][j]]
                haps.append((Hs, blocks, vv))
            ev, mu, det = repeat_representations(R, haps)
            rep_counts[route + "_events"] += ev; rep_counts[route + "_multi"] += mu
    per.close()
    with open(os.path.join(a.out, "msa_summary.txt"), "w") as o:
        def P(s): print(s); o.write(s + "\n")
        P(f"genes {S['genes']} (failed {len(fails)}: {fails[:3]}); mafft wall {wall:.0f}s with {a.threads} processes, mafft CPU sum {S['mafft_s']:.0f}s")
        P(f"jointly aligned bp (sum over haplotypes) {S['joint_bp']}")
        P(f"per-haplotype calls: shared {S['shared_calls']}, pairwise only {S['pair_only_calls']}, MSA only {S['msa_only_calls']}")
        for k in sorted(x for x in S if x.startswith(("pair_only_", "msa_only_")) and x not in ("pair_only_calls", "msa_only_calls")): P(f"  {k} {S[k]}")
        P(f"joint sites: pairwise {S['sites_pair']}, MSA {S['sites_msa']}, shared {S['sites_shared']}")
        P(f"genotype concordance at shared sites (cells non-missing in both): {S['cells_conc']}/{S['cells']} = {S['cells_conc'] / max(1, S['cells']):.4f}; SNP sites {S['cells_snp_conc']}/{S['cells_snp']} = {S['cells_snp_conc'] / max(1, S['cells_snp']):.4f}")
        for r in ("pair", "msa"):
            e, m = rep_counts[r + "_events"], rep_counts[r + "_multi"]
            P(f"simple-repeat indel events ({r}): {e}, with > 1 representation across haplotypes {m} = {m / max(1, e):.4f}")
