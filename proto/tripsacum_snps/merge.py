#!/usr/bin/env python3
"""Joint variant table over haplotypes from align_call.py gene pickles, with annotation classes.

    merge.py --in PILOT_DIR --genes pilot_genes.tsv --assemblies assemblies_fasta.tsv --gff REF.gff --out PILOT_DIR

Outputs (in --out):
  sites.tsv            one row per alt allele: site, chrom, pos (1-based, VCF style with anchor base for indels), ref, alt,
                       type (SNP / del / ins small; DEL / INS >= 50 bp symbolic), length, ins_hashes, gene, region class,
                       cds effect, in_simple_repeat, counts of genotype codes
  geno.npz             geno int8 sites x haplotypes (0 ref, 1 alt, -1 missing = not aligned, 2 other alt at the site or
                       overlapped by another variant of the haplotype, e.g. inside its deletion); names
  aligned_intervals.tsv per gene x haplotype: 1-based closed reference intervals aligned (deleted bases count as aligned)
  hap_alleles.tsv      per gene: haplotype allele id per assembly (identical genotype strings over the gene's rows share an
                       id; '.' when the haplotype has no aligned base), and hap_strings.tsv.gz with the strings themselves
Large insertions at the same position are one allele when their lengths are within 10% (single linkage on sorted lengths);
the distinct sequence hashes are listed. Cut-offs are first choices.
"""
import argparse, collections, gzip, os, pickle, sys, bisect
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_assemblies, read_gff, repeat_mask, revcomp, span, joint_table

ap = argparse.ArgumentParser()
for x in ("in", "genes", "assemblies", "gff", "out"): ap.add_argument("--" + x, required=True)
ap.add_argument("--ins-len-tol", type=float, default=0.10)
ap.add_argument("--dedupe", action="store_true", help="write a site once when overlapping gene regions both hold it (first gene in list order)")
a = ap.parse_args()
names = [n for n, f in read_assemblies(a.assemblies)]; nH = len(names)
genes = [l.split("\t")[0].strip() for l in open(a.genes) if l.strip() and l.split("\t")[0].strip() != "gene"]
GFF = read_gff(a.gff, set(genes))

CODE = {}
bases = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, b1 in enumerate(bases):
    for j, b2 in enumerate(bases):
        for k, b3 in enumerate(bases): CODE[b1 + b2 + b3] = aas[16 * i + 4 * j + k]

def gene_class(d, R0, R):
    """Per region position: class code and CDS helpers."""
    L = len(R); cls = np.full(L, "flank", dtype=object)
    s0, e0 = d["start0"] - R0, d["end"] - R0
    cls[max(0, s0):min(L, e0)] = "intron"
    for k in ("utr5", "utr3"):
        for s, e in d[k]: cls[max(0, s - R0):max(0, e - R0)] = "UTR"
    for s, e in d["cds"]: cls[max(0, s - R0):max(0, e - R0)] = "CDS"
    splice = {}
    for s, e in d["introns"]:
        s -= R0; e -= R0
        if d["strand"] == "+": don, acc = (s, s + 2), (e - 2, e)
        else: don, acc = (e - 2, e), (s, s + 2)
        for p in range(*don): splice[p] = "splice_donor"
        for p in range(*acc): splice[p] = "splice_acceptor"
    cpos = [p for s, e in d["cds"] for p in range(s, e)]
    if d["strand"] == "-": cpos = cpos[::-1]
    cidx = {p: i for i, p in enumerate(cpos)}
    return cls, splice, cpos, cidx

def cds_effect(p, alt, d, R0, R, cpos, cidx):
    i = cidx[p]; c0 = i - i % 3
    if c0 + 3 > len(cpos): return "cds_partial_codon"
    cod = [R[q - R0] for q in cpos[c0:c0 + 3]]
    if d["strand"] == "-": cod = [revcomp(b) for b in cod]
    new = list(cod); new[i - c0] = alt if d["strand"] == "+" else revcomp(alt)
    r = "".join(cod); n = "".join(new)
    if r not in CODE or n not in CODE: return "cds_N"
    if c0 == 0 and r == "ATG" and n != "ATG": return "start_lost"
    if CODE[n] == "*" and CODE[r] != "*": return "stop_gained"
    if CODE[r] == "*" and CODE[n] != "*": return "stop_lost"
    return "synonymous" if CODE[r] == CODE[n] else "nonsynonymous"

G = []; outdir = a.out; n_rows = 0; seen = set(); n_dup = 0
so = open(os.path.join(outdir, "sites.tsv"), "w")   # streamed
so.write("site\tchrom\tpos\tref\talt\ttype\tlength\tins_hashes\tgene\tregion_class\tcds_effect\tin_simple_repeat\tn_alt\tn_ref\tn_missing\tn_other\n")
iv_out = open(os.path.join(outdir, "aligned_intervals.tsv"), "w"); iv_out.write("gene\tassembly\tstatus\tchrom\tstart\tend\n")
ha_out = open(os.path.join(outdir, "hap_alleles.tsv"), "w"); ha_out.write("gene\tn_sites\t" + "\t".join(names) + "\n")
hs_out = gzip.open(os.path.join(outdir, "hap_strings.tsv.gz"), "wt"); hs_out.write("gene\tassembly\tallele_id\tstring\n")
for g in genes:
    d = pickle.load(gzip.open(os.path.join(a.__dict__["in"], "genes", g + ".pkl.gz")))
    R0, R = d["R0"], d["ref"]; chrom = d["chrom"]; ann = GFF[g]
    cls, splice, cpos, cidx = gene_class(ann, R0, R)
    rep = repeat_mask(R); rstarts = [s for s, e in rep]
    def in_rep(s, e):                                            # any repeat base within [s - 1, e] (region coords)
        i = bisect.bisect_right(rstarts, e) - 1
        while i >= 0 and rep[i][1] >= s - 1:
            if rep[i][0] <= e and rep[i][1] > s - 1: return True
            i -= 1
        return False
    H = [d["haps"].get(n, {"status": "absent", "variants": [], "intervals": []}) for n in names]
    for n, h in zip(names, H):
        for s, e in h["intervals"]: iv_out.write(f"{g}\t{n}\t{h['status']}\t{chrom}\t{s + 1}\t{e}\n")
        if not h["intervals"]: iv_out.write(f"{g}\t{n}\t{h['status']}\t{chrom}\t.\t.\n")
    keys, alle, hap_rows, keyed = joint_table([h["variants"] for h in H], [h["intervals"] for h in H], a.ins_len_tol)
    ivs = [[(s - R0, e - R0) for s, e in h["intervals"]] for h in H]
    keep = np.ones(len(keys), bool)
    for ri, k in enumerate(keys):
        carriers = alle[k]; v0 = carriers[0][1]; vx = (v0[0] - R0,) + tuple(v0[1:])
        # annotation
        kd, s, e = span(vx)
        if v0[3] == "SNP":
            p = s
            if p in splice: c = splice[p]; eff = ""
            else:
                c = cls[p]; eff = cds_effect(p + R0, v0[2], ann, R0, R, cpos, cidx) if c == "CDS" else ""
        else:
            lo, hi = (s, e) if kd == "D" else (s - 1, s + 1)
            cs = set(cls[max(0, lo):min(len(R), hi)]); sp = [splice[q] for q in range(lo, hi) if q in splice] if kd == "D" else []
            c = "CDS" if "CDS" in cs else (sp[0] if sp else "UTR" if "UTR" in cs else "intron" if "intron" in cs else "flank")
            if kd == "I" and c == "CDS" and not (cls[s - 1] == "CDS" and s < len(R) and cls[s] == "CDS"): c = "UTR" if "UTR" in cs else "intron" if "intron" in cs else "CDS"
            eff = ("cds_indel_inframe" if v0[4] % 3 == 0 else "cds_indel_frameshift") if c == "CDS" else ""
        if v0[3] == "INS":
            lens = sorted(v[4] for j, v in carriers); length = lens[len(lens) // 2]
            hashes = ",".join(sorted({v[5] for j, v in carriers}))
        else: length = v0[4]; hashes = ""
        alt = "<INS>" if v0[3] == "INS" else v0[2]
        reps = in_rep(s, e if kd != "I" else s)
        col = hap_rows[ri]
        if a.dedupe:
            sk = (chrom, v0[0], v0[1], alt, v0[3], length)
            if sk in seen: keep[ri] = False; n_dup += 1; continue
            seen.add(sk)
        so.write("\t".join(map(str, (n_rows, chrom, v0[0] + 1, v0[1], alt, v0[3], length, hashes, g, c, eff, int(reps),
                     int((col == 1).sum()), int((col == 0).sum()), int((col == -1).sum()), int((col == 2).sum())))) + "\n"); n_rows += 1
    G.append(hap_rows[keep])
    # haplotype allele strings
    ids = {}; out = []
    for j, n in enumerate(names):
        if not ivs[j]: out.append("."); hs_out.write(f"{g}\t{n}\t.\t\n"); continue
        sstr = "".join({0: "0", 1: "1", -1: ".", 2: "x"}[int(x)] for x in hap_rows[:, j])
        hid = ids.setdefault(sstr, len(ids)); out.append(str(hid)); hs_out.write(f"{g}\t{n}\t{hid}\t{sstr}\n")
    ha_out.write(f"{g}\t{len(keys)}\t" + "\t".join(out) + "\n")
iv_out.close(); ha_out.close(); hs_out.close()
geno = np.concatenate(G) if G else np.zeros((0, nH), np.int8)
np.savez_compressed(os.path.join(outdir, "geno.npz"), geno=geno, names=np.array(names))
so.close()
print(f"{n_rows} allele rows, {len(genes)} genes, geno {geno.shape}; duplicate rows skipped (overlapping regions) {n_dup}", file=sys.stderr)
