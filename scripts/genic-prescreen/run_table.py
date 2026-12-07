#!/usr/bin/env python3
"""One row per line of a prescreen_from_fasta.sh run: gVCF coverage of the reference, flagged intervals / bp per
class (from <name>.vs-<REF>.flagged.bed), wall time and peak RSS per step (from logs/*.time).

usage: run_table.py --run-dir OUT --ref-name REF [--out table.tsv]   (several --run-dir/--ref-name pairs allowed)
Reference length = sum of the gVCF ##contig lengths (every reference sequence); covered = bases with a gVCF record
(screened contigs minus the 'unaligned' class of OUT.windows.tsv)."""
import argparse, glob, gzip, json, os, re, sys

STEPS = ["asmqc", "bgzip", "index", "prescreen"]
CLS = ["snp_cluster", "deletion", "replacement"]


def gtime(path):
    if not os.path.exists(path):
        return "", ""
    t = open(path).read()
    m = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", t)
    r = re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)
    sec = ""
    if m:
        p = [float(x) for x in m.group(1).split(":")]
        sec = round(sum(v * 60 ** i for i, v in enumerate(reversed(p))), 1)
    return sec, (round(int(r.group(1)) / 1e6, 2) if r else "")


def ref_len(gvcf):
    n = 0
    with gzip.open(gvcf, "rt") as fh:
        for l in fh:
            if not l.startswith("##"):
                break
            m = re.match(r"##contig=<ID=[^,>]+,length=(\d+)", l)
            if m:
                n += int(m.group(1))
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", action="append", required=True)
    ap.add_argument("--ref-name", action="append", required=True)
    ap.add_argument("--out", default="-")
    a = ap.parse_args()
    rows = []
    for d, ref in zip(a.run_dir, a.ref_name):
        for bed in sorted(glob.glob(f"{d}/prescreen/*.vs-{ref}.flagged.bed")):
            p = os.path.basename(bed)[:-len(".flagged.bed")]
            line = p[:-len(f".vs-{ref}")]
            s = json.load(open(f"{d}/prescreen/{p}.summary.json"))
            unal = 0
            with open(f"{d}/prescreen/{p}.windows.tsv") as fh:
                h = fh.readline().rstrip("\n").split("\t"); k = h.index("unaligned_bp")
                for l in fh:
                    unal += int(l.split("\t")[k])
            gv = f"{d}/gvcf/{p}.g.vcf.gz"
            rl = ref_len(gv) if os.path.exists(gv) else 0
            cov = s.get("screened_bp", s.get("genic_bp", 0)) - unal
            r = dict(line=line, reference=ref, ref_bp=rl, covered_bp=cov, covered_frac=round(cov / rl, 4) if rl else "",
                     n_genes=s.get("n_genes", 0))
            fb = s.get("flagged_bed", {})
            for c in CLS:
                r[f"{c}_n"] = fb.get(c, {}).get("n", 0); r[f"{c}_bp"] = fb.get(c, {}).get("bp", 0)
                r[f"{c}_pct_ref"] = round(100 * r[f"{c}_bp"] / rl, 3) if rl else ""
            for st in STEPS:
                r[f"{st}_sec"], r[f"{st}_rss_gb"] = gtime(f"{d}/logs/{p}.{st}.time")
            rows.append(r)
    if not rows:
        sys.exit("no flagged BEDs found")
    fo = sys.stdout if a.out == "-" else open(a.out, "w")
    cols = list(rows[0].keys())
    fo.write("\t".join(cols) + "\n")
    for r in rows:
        fo.write("\t".join(str(r[c]) for c in cols) + "\n")


if __name__ == "__main__":
    main()
