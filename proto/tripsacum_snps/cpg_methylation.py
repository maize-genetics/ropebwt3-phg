#!/usr/bin/env python3
"""C>T at CpG split by methylation of one plant (C009 HiFi 5mC on Florida a), joined to the gene-region SNP sites.

    cpg_methylation.py --in RUN_DIR --genes genes_list.tsv --gff REF.gff --cpg .../cns/umr/cpg/C009 \
        --out-dir RUN_DIR/cpgmeth --fig FIG.png --procs 8

Definitions copied from biochecks.py section 3 (so the unsplit totals reproduce it): available reference position =
positions 1..L-2 of a gene region with >= 2 of the 24 full haplotypes (all but the T066p gametes) aligned and not deleted;
contexts on the reference, strand collapsed to the C/T base (a G is the C of the other strand: G with C before = CpG);
a SNP counts when >= 1 full haplotype carries the alt; polarised = minor allele among the one-per-plant set (>= 2 called)
taken as derived. Positions are counted once per gene region (overlapping regions count twice, as in biochecks).
Region class per position as biochecks (CDS_4fold and CDS_other merged to CDS; UTR; intron; flank).

Methylation: both strands of a CpG summed at the C (cns_umr_cpg.py); the G site of a CpG takes the value of its C.
Bins on cov >= 5 (first choices given by the caller): low m <= 0.2, 0.2 < m <= 0.5, 0.5 < m < 0.8, high m >= 0.8; ten
bins [0,0.1) .. [0.9,1.0] (uncalibrated first choice: left-closed, last closed). Coverage < 5 kept as its own row.
Neighbourhood control (uncalibrated first choice): an A/T site is "near high" when >= 1 CpG of the whole chromosome with
cov >= 5 and m >= 0.8 has its C within 50 bp and none with m <= 0.2; "near low" the reverse; "both"; "neither".
C009 check: C009-T009 and C009-T086 (geno names containing C009); C>T_ex = C>T segregating among the 22 other full haplotypes.
"""
import argparse, collections, gzip, os, pickle, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_gff, T066, ONE_PER_PLANT
ap = argparse.ArgumentParser()
for x in ("in", "genes", "gff", "cpg", "out-dir", "fig"): ap.add_argument("--" + x, required=True)
ap.add_argument("--procs", type=int, default=8); ap.add_argument("--chroms", default=",".join(f"chr{i}" for i in range(1, 19)))
a = ap.parse_args(); IN = a.__dict__["in"]; OD = a.out_dir; os.makedirs(OD, exist_ok=True)
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
NAMES = [str(n) for n in np.load(os.path.join(IN, "geno.npz"))["names"]]; NI = {n: i for i, n in enumerate(NAMES)}
FULL = [NI[n] for n in NAMES if n not in T066]; OPP = [NI[n] for n in ONE_PER_PLANT]
C9 = [NI[n] for n in NAMES if "C009" in n]; FULLX = [j for j in FULL if j not in C9]
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
def subtype(r, x):
    if r in "GA": r, x = COMP[r], COMP.get(x, "N")
    return f"{r}>{x}"
RC = ["flank", "intron", "UTR", "CDS"]                      # codes 0..3
# context codes: 0 none, 1 CpG, 2 CHG, 3 CHH, 4 A/T
# CpG methylation group codes (one scheme each): B4 0..3 bins, 4 cov<5 (incl. 0); B10 0..9, 10 cov<5
B4L = ["0-0.2", "0.2-0.5", "0.5-0.8", "0.8-1", "cov<5"]; B10L = [f"{i / 10:.1f}-{(i + 1) / 10:.1f}" for i in range(10)] + ["cov<5"]
NEAR = ["neither", "near high", "near low", "both"]
COVB = [0, 1, 3, 5, 10, 20, 50]                              # coverage histogram edges for the caveat table (descriptive)
def b4(cov, fr):
    b = np.where(fr <= 0.2, 0, np.where(fr <= 0.5, 1, np.where(fr < 0.8, 2, 3)))
    return np.where(cov >= 5, b, 4)
def b10(cov, fr):
    return np.where(cov >= 5, np.minimum((fr * 10).astype(np.int64), 9), 10)

def work(ch):
    GFF = read_gff(a.gff, set(g for g in genes if g.split("_gene")[0] == ch))
    gl = [g for g in genes if g.split("_gene")[0] == ch]
    GN = np.load(os.path.join(IN, "geno.npz"))["geno"]
    M = np.load(f"{a.cpg}.{ch}.npz"); mpos, mcov, mmet = M["pos"], M["cov"].astype(np.int64), M["meth"].astype(np.int64)
    mfr = np.where(mcov > 0, mmet / np.maximum(mcov, 1), 0.0)
    hi_c = np.concatenate(([0], np.cumsum((mcov >= 5) & (mfr >= 0.8))))
    lo_c = np.concatenate(([0], np.cumsum((mcov >= 5) & (mfr <= 0.2))))
    gs = set(gl); rows = collections.defaultdict(list)
    with open(os.path.join(IN, "sites.tsv")) as f:
        hd = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(hd)}
        for l in f:
            x = l.split("\t", 10)
            if x[ix["chrom"]] != ch or x[ix["type"]] != "SNP" or x[ix["gene"]] not in gs: continue
            rows[x[ix["gene"]]].append((int(x[ix["site"]]), int(x[ix["pos"]]) - 1, x[ix["ref"]], x[ix["alt"]]))
    D = collections.Counter()            # (scheme, rc, group, stat) -> count
    chk = collections.Counter()
    covtab = collections.Counter()       # caveat: (c9state, stat)
    for g in gl:
        d = pickle.load(gzip.open(os.path.join(IN, "genes", g + ".pkl.gz"))); R0, R = d["R0"], d["ref"]; L_ = len(R); ann = GFF[g]
        chk["lower"] += sum(1 for c in R if c.islower())
        cov = np.zeros(L_, np.int16)
        for j, n in enumerate(NAMES):
            if j not in FULL: continue
            h = d["haps"][n]; arr = np.zeros(L_, bool)
            for s, e in h["intervals"]: arr[s - R0:e - R0] = True
            for v in h["variants"]:
                if v[3] in ("del", "DEL"): arr[max(0, v[0] + 1 - R0):max(0, v[0] + 1 + v[4] - R0)] = False
            cov += arr
        cls = np.zeros(L_, np.int8); cls[max(0, ann["start0"] - R0):max(0, ann["end"] - R0)] = 1
        for k in ("utr5", "utr3"):
            for s, e in ann[k]: cls[max(0, s - R0):max(0, e - R0)] = 2
        for s, e in ann["cds"]: cls[max(0, s - R0):max(0, e - R0)] = 3
        # contexts, exactly as ctx_class (N beyond the ends)
        Rp = "NN" + R + "NN"; b = np.frombuffer(Rp.encode(), np.uint8)
        c0 = b[2:-2]; n1 = b[3:-1]; n2 = b[4:]; p1 = b[1:-3]; p2 = b[:-4]
        C, G, A, T = ord("C"), ord("G"), ord("A"), ord("T")
        ctx = np.zeros(L_, np.int8)
        isC = c0 == C; isG = c0 == G
        ctx[isC] = np.where(n1[isC] == G, 1, np.where(n2[isC] == G, 2, 3))
        ctx[isG] = np.where(p1[isG] == C, 1, np.where(p2[isG] == C, 2, 3))
        ctx[(c0 == A) | (c0 == T)] = 4
        av = np.zeros(L_, bool); av[1:L_ - 1] = cov[1:L_ - 1] >= 2
        # methylation of CpG sites (C position on the chromosome)
        q = np.arange(L_); cpgs = av & (ctx == 1)
        cpos = R0 + q - (isG).astype(np.int64)
        k = np.searchsorted(mpos, cpos); k = np.minimum(k, len(mpos) - 1); found = mpos[k] == cpos
        chk["cpg_sites"] += int(cpgs.sum()); chk["cpg_sites_not_in_meth_table"] += int((cpgs & ~found).sum())
        scov = np.where(found, mcov[k], 0); sfr = np.where(found, mfr[k], 0.0)
        g4 = b4(scov, sfr); g10 = b10(scov, sfr)
        # neighbourhood of A/T sites (C of CpG within 50 bp, whole chromosome)
        lo_i = np.searchsorted(mpos, R0 + q - 50); hi_i = np.searchsorted(mpos, R0 + q + 51)
        nh = (hi_c[hi_i] - hi_c[lo_i]) > 0; nl = (lo_c[hi_i] - lo_c[lo_i]) > 0
        near = nh.astype(np.int8) + 2 * nl.astype(np.int8)
        def den(mask, scheme, grp):
            for rc in range(4):
                mm = mask & (cls == rc)
                if not mm.any(): continue
                if np.isscalar(grp): D[(scheme, rc, grp, "n")] += int(mm.sum())
                else:
                    for gv, cnt in zip(*np.unique(grp[mm], return_counts=True)): D[(scheme, rc, int(gv), "n")] += int(cnt)
        den(av & (ctx == 1), "ctx", "CpG"); den(av & (ctx == 2), "ctx", "CHG"); den(av & (ctx == 3), "ctx", "CHH"); den(av & (ctx == 4), "ctx", "T")
        den(cpgs, "b4", g4); den(cpgs, "b10", g10); den(av & (ctx == 4), "near", near)
        den(av & ((ctx == 2) | (ctx == 3)), "nearC", near)   # CHG+CHH sites by neighbourhood (extra)
        # caveat denominators: all available CpG sites by coverage class
        for cb, cnt in zip(*np.unique(np.digitize(scov[cpgs], COVB[1:]), return_counts=True)): covtab[("all", "covbin", int(cb))] += int(cnt)
        covtab[("all", "n")] += int(cpgs.sum()); covtab[("all", "cov5")] += int((cpgs & (scov >= 5)).sum())
        covtab[("all", "sumfr5")] += float(sfr[cpgs & (scov >= 5)].sum()); covtab[("all", "low5")] += int((cpgs & (scov >= 5) & (sfr <= 0.2)).sum())
        covtab[("all", "sumcov")] += int(scov[cpgs].sum())
        for sid, pos, r, x in rows.get(g, []):
            qq = pos - R0
            if not (1 <= qq < L_ - 1) or cov[qq] < 2: continue
            col = GN[sid]
            if not any(col[j] == 1 for j in FULL): continue
            st = subtype(r, x); c = int(ctx[qq]); rc = int(cls[qq])
            exseg = any(col[j] == 1 for j in FULLX)
            al = [col[j] for j in OPP if col[j] in (0, 1)]; st2 = None
            if len(al) >= 2:
                st2 = st if sum(al) / len(al) <= 0.5 else subtype(x, r)
            def add(scheme, grp):
                if st[0] == ("C" if c != 4 else "T"):
                    D[(scheme, rc, grp, st)] += 1
                    if st == "C>T" and exseg: D[(scheme, rc, grp, "C>T_ex")] += 1
                if st2 and st2[0] == ("C" if c != 4 else "T"): D[(scheme, rc, grp, "pol " + st2)] += 1
            cn = ["", "CpG", "CHG", "CHH", "T"][c]
            if st2: D[("polrep", rc, cn if st2[0] == "C" else "T", st2)] += 1     # biochecks' polarised key, for reproduction
            if c == 4: add("ctx", "T"); add("near", int(near[qq]))
            elif c in (2, 3): add("ctx", "CHG" if c == 2 else "CHH"); add("nearC", int(near[qq]))
            elif c == 1:
                add("ctx", "CpG"); add("b4", int(g4[qq])); add("b10", int(g10[qq]))
                if st == "C>T":
                    c9 = [col[j] for j in C9]
                    s9 = "C009 missing/other" if any(v not in (0, 1) for v in c9) else f"C009 T on {sum(c9)} of 2"
                    for key in (s9, "any C>T"):
                        covtab[(key, "n")] += 1; covtab[(key, "cov5")] += int(scov[qq] >= 5); covtab[(key, "sumcov")] += int(scov[qq])
                        covtab[(key, "covbin", int(np.digitize(scov[qq], COVB[1:])))] += 1
                        if scov[qq] >= 5: covtab[(key, "sumfr5")] += float(sfr[qq]); covtab[(key, "low5")] += int(sfr[qq] <= 0.2)
    print(f"  {ch} done: {len(gl)} genes", file=sys.stderr, flush=True)
    return ch, D, chk, covtab

if __name__ == "__main__":
    CH = a.chroms.split(",")
    D = collections.Counter(); CHK = collections.Counter(); COV = collections.Counter(); PERCH = {}
    with Pool(min(a.procs, 8)) as p:
        for ch, d, c, cv in p.imap_unordered(work, CH): D.update(d); CHK.update(c); COV.update(cv); PERCH[ch] = d
    pickle.dump(dict(D=D, CHK=CHK, COV=COV, PERCH=PERCH), gzip.open(os.path.join(OD, "counts.pkl.gz"), "wb"))
    OUT = open(os.path.join(OD, "cpg_methylation.txt"), "w")
    def P(*s):
        t = " ".join(map(str, s)); print(t); OUT.write(t + "\n")
    def S(Dd, scheme, grp, stat, rcs=range(4)): return sum(Dd[(scheme, rc, grp, stat)] for rc in rcs)
    def rate(Dd, scheme, grp, stat, rcs=range(4)):
        n = S(Dd, scheme, grp, "n", rcs); return S(Dd, scheme, grp, stat, rcs) / n if n else float("nan")
    ALLRC = [("all", range(4))] + [(RC[i], [i]) for i in (3, 2, 1, 0)]
    P(f"run: {IN}; genes {len(genes)}; methylation {a.cpg}.chr*.npz; C009 haplotypes {[NAMES[j] for j in C9]}")
    P(f"checks: available CpG sites {CHK['cpg_sites']}, of which not a CpG in the methylation table {CHK['cpg_sites_not_in_meth_table']}; lowercase reference bases {CHK['lower']}")
    P("\n== 0. reproduction of biochecks.txt section 3 (all classes) ==")
    P("type\tCpG\tCHG\tCHH\tA/T sites")
    for st in ("C>T", "C>A", "C>G"): P(f"{st}\t" + "\t".join(f"{rate(D, 'ctx', c, st):.5f}" for c in ("CpG", "CHG", "CHH")))
    for st in ("T>C", "T>A", "T>G"): P(f"{st}\t\t\t\t{rate(D, 'ctx', 'T', st):.5f}")
    P(f"available sites: CpG {S(D, 'ctx', 'CpG', 'n')}, CHG {S(D, 'ctx', 'CHG', 'n')}, CHH {S(D, 'ctx', 'CHH', 'n')}, A/T {S(D, 'ctx', 'T', 'n')}")
    P("polarised: " + ", ".join(f"{st}@{c} {S(D, 'polrep', c, st)}" for st, c in [("C>T", "CpG"), ("C>T", "CHG"), ("C>T", "CHH"), ("C>A", "CpG"), ("C>G", "CpG"), ("C>A", "CHH"), ("C>G", "CHH"), ("T>C", "T"), ("T>A", "T"), ("T>G", "T")]))
    stats = ["C>T", "C>A", "C>G", "pol C>T", "pol C>A", "pol C>G", "C>T_ex"]
    tsv = open(os.path.join(OD, "cpg_methylation_bins.tsv"), "w")
    tsv.write("region_class\tscheme\tgroup\tn_sites\t" + "\t".join(stats + ["T>C", "T>A", "T>G", "pol T>C"]) + "\t" +
              "\t".join("rate " + s for s in stats + ["T>C", "pol T>C"]) + "\n")
    def tsvrow(lab, rcs, scheme, grp, glab):
        n = S(D, scheme, grp, "n", rcs); cs = [S(D, scheme, grp, s, rcs) for s in stats + ["T>C", "T>A", "T>G", "pol T>C"]]
        rs = [rate(D, scheme, grp, s, rcs) for s in stats + ["T>C", "pol T>C"]]
        tsv.write(f"{lab}\t{scheme}\t{glab}\t{n}\t" + "\t".join(map(str, cs)) + "\t" + "\t".join(f"{r:.6f}" for r in rs) + "\n")
    for lab, rcs in ALLRC:
        P(f"\n== 1. CpG C sites by C009 methylation, region class: {lab} (rates per available CpG C site; strand collapsed) ==")
        P("bin\tCpG C sites\tshare\tC>T\tC>A\tC>G\tpol C>T\tpol C>A\tpol C>G\tC>T_ex (no C009)")
        ncpg = S(D, "ctx", "CpG", "n", rcs)
        for scheme, labs in (("b4", B4L), ("b10", B10L)):
            for gi_, gl_ in enumerate(labs):
                n = S(D, scheme, gi_, "n", rcs)
                P(f"{scheme}:{gl_}\t{n}\t{n / max(1, ncpg):.3f}\t" + "\t".join(f"{rate(D, scheme, gi_, s, rcs):.5f}" for s in stats))
                tsvrow(lab, rcs, scheme, gi_, gl_)
            P("")
        for c in ("CpG", "CHG", "CHH"):
            P(f"ctx:{c}\t{S(D, 'ctx', c, 'n', rcs)}\t\t" + "\t".join(f"{rate(D, 'ctx', c, s, rcs):.5f}" for s in stats)); tsvrow(lab, rcs, "ctx", c, c)
        P(f"ctx:A/T\t{S(D, 'ctx', 'T', 'n', rcs)}\t\tT>C {rate(D, 'ctx', 'T', 'T>C', rcs):.5f}\tT>A {rate(D, 'ctx', 'T', 'T>A', rcs):.5f}\tT>G {rate(D, 'ctx', 'T', 'T>G', rcs):.5f}\tpol T>C {rate(D, 'ctx', 'T', 'pol T>C', rcs):.5f}")
        tsvrow(lab, rcs, "ctx", "T", "A/T")
        for gi_, gl_ in enumerate(NEAR): tsvrow(lab, rcs, "near", gi_, "A/T " + gl_); tsvrow(lab, rcs, "nearC", gi_, "CHG+CHH " + gl_)
    tsv.close()
    P("\n== 2. ratios of C>T rate at high-methylation CpG (m >= 0.8, cov >= 5) ==")
    P("class\tstat\thigh/low(<=0.2)\thigh/CHH\thigh/nonCpG C (CHG+CHH)\tlow/nonCpG C\tCpG cov<5 / nonCpG C")
    def nonc(Dd, st, rcs):
        n = S(Dd, "ctx", "CHG", "n", rcs) + S(Dd, "ctx", "CHH", "n", rcs)
        return (S(Dd, "ctx", "CHG", st, rcs) + S(Dd, "ctx", "CHH", st, rcs)) / max(1, n)
    for lab, rcs in ALLRC:
        for st in ("C>T", "pol C>T", "C>T_ex", "C>A", "C>G"):
            h = rate(D, "b4", 3, st, rcs); lo = rate(D, "b4", 0, st, rcs); nc = nonc(D, st, rcs)
            P(f"{lab}\t{st}\t{h / lo:.2f}\t{h / rate(D, 'ctx', 'CHH', st, rcs):.2f}\t{h / nc:.2f}\t{lo / nc:.2f}\t{rate(D, 'b4', 4, st, rcs) / nc:.2f}")
    P("per chromosome, all classes, C>T high/low: " + ", ".join(f"{ch} {rate(PERCH[ch], 'b4', 3, 'C>T') / rate(PERCH[ch], 'b4', 0, 'C>T'):.2f}" for ch in CH))
    pc = [rate(PERCH[ch], 'b4', 3, 'C>T') / rate(PERCH[ch], 'b4', 0, 'C>T') for ch in CH]
    P(f"  range {min(pc):.2f} - {max(pc):.2f}, median {np.median(pc):.2f}")
    P("\n== 3. local-rate control: A/T sites (and CHG+CHH sites) by CpG neighbourhood within 50 bp ==")
    P("class\tgroup\tA/T sites\tT>C\tT>A\tT>G\tpol T>C\t| CHG+CHH sites\tC>T\tC>A\tC>G")
    for lab, rcs in ALLRC:
        for gi_, gl_ in enumerate(NEAR):
            P(f"{lab}\t{gl_}\t{S(D, 'near', gi_, 'n', rcs)}\t" + "\t".join(f"{rate(D, 'near', gi_, s, rcs):.5f}" for s in ("T>C", "T>A", "T>G", "pol T>C")) +
              f"\t| {S(D, 'nearC', gi_, 'n', rcs)}\t" + "\t".join(f"{rate(D, 'nearC', gi_, s, rcs):.5f}" for s in ("C>T", "C>A", "C>G")))
    P("class\tCpG C>T high/low\tA/T T>C near-high/near-low\tCHG+CHH C>T near-high/near-low\tCpG ratio / A/T ratio\tpol CpG high/low / pol A/T")
    for lab, rcs in ALLRC:
        r1 = rate(D, "b4", 3, "C>T", rcs) / rate(D, "b4", 0, "C>T", rcs); r2 = rate(D, "near", 1, "T>C", rcs) / rate(D, "near", 2, "T>C", rcs)
        r3 = rate(D, "nearC", 1, "C>T", rcs) / rate(D, "nearC", 2, "C>T", rcs)
        p1 = rate(D, "b4", 3, "pol C>T", rcs) / rate(D, "b4", 0, "pol C>T", rcs); p2 = rate(D, "near", 1, "pol T>C", rcs) / rate(D, "near", 2, "pol T>C", rcs)
        P(f"{lab}\t{r1:.2f}\t{r2:.2f}\t{r3:.2f}\t{r1 / r2:.2f}\t{p1 / p2:.2f}")
    P("\n== 4. caveats: methylation plant C009 is not the reference ==")
    n = COV[("all", "n")]
    P(f"available CpG C sites {n}; with cov >= 5: {COV[('all', 'cov5')] / n:.3f}; with no call (cov 0): {COV[('all', 'covbin', 0)] / n:.3f}")
    P("group (CpG C sites)\tsites\tmean cov\tshare cov>=5\tmean m (cov>=5)\tshare low (m<=0.2) of cov>=5\tcoverage classes " + " ".join(f"[{COVB[i]},{COVB[i + 1] if i + 1 < len(COVB) else 'inf'})" for i in range(len(COVB))))
    for key in ("all", "any C>T", "C009 T on 0 of 2", "C009 T on 1 of 2", "C009 T on 2 of 2", "C009 missing/other"):
        m_ = COV[(key, "n")]
        if not m_: continue
        c5 = COV[(key, "cov5")]
        P(f"{key}\t{m_}\t{COV[(key, 'sumcov')] / m_:.2f}\t{c5 / m_:.3f}\t{COV[(key, 'sumfr5')] / max(1, c5):.3f}\t{COV[(key, 'low5')] / max(1, c5):.3f}\t" +
          " ".join(f"{COV[(key, 'covbin', i)] / m_:.3f}" for i in range(len(COVB))))
    OUT.close()
    # ---- figure
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 16})
    fig, ax = plt.subplots(figsize=(10, 6.5))
    x10 = np.arange(10) * 0.1 + 0.05; y10 = [rate(D, "b10", i, "C>T") for i in range(10)]
    x4 = [0.1, 0.35, 0.65, 0.9]; y4 = [rate(D, "b4", i, "C>T") for i in range(4)]
    ax.plot(x10, y10, "o-", color="#1f5fa8", lw=2, ms=7, label="CpG, 10 bins")
    ax.plot(x4, y4, "s", color="#c0392b", ms=11, label="CpG, 4 bins")
    ax.axhline(rate(D, "ctx", "CHG", "C>T"), color="#555555", ls="--", lw=2, label="CHG (all)")
    ax.axhline(rate(D, "ctx", "CHH", "C>T"), color="#999999", ls=":", lw=2.5, label="CHH (all)")
    ax.axhline(rate(D, "b4", 4, "C>T"), color="#2e8b57", ls="-.", lw=2, label="CpG, C009 cov < 5")
    ax.set_xlabel("CpG methylation in C009 (HiFi 5mC, cov >= 5)", fontsize=16)
    ax.set_ylabel("segregating C>T per available site", fontsize=16)
    ax.tick_params(labelsize=14); ax.set_xlim(0, 1); ax.set_ylim(0, None)
    ax.legend(fontsize=14, frameon=False, loc="upper left")
    ax.set_title("C>T at CpG by methylation, 33,776 gene regions, 24 haplotypes", fontsize=16)
    fig.tight_layout(); fig.savefig(a.fig, dpi=150)
