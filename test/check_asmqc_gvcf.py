#!/usr/bin/env python3
"""Checks `asmqc-fa --gvcf` output on the make_asmqc_fixture.py pair (used by run_asmqc.sh).

Rebuilds the assembly from REF + the gVCF records over the syntenic, forward part of REF chr1
[first covered base, 1,000,000) -- SNPs, 3 bp indels, the 3 kb replacement, the 5 kb insertion, the
20 kb deletion -- and requires it to equal the matching stretch of CAND chr1 exactly. Also checks
coverage rules: records sorted and non-overlapping, every record's REF equals the reference, the
inverted block is covered and flagged INV, the translocated 100 kb of chr2 is left uncovered, and
the deleted part of the chr3 LTR element is a deletion. Prints KEY=0/1 lines for the shell test.
"""
import sys
d = sys.argv[1]

def fasta(fn):
    seqs, name, buf = {}, None, []
    for line in open(fn):
        if line.startswith('>'):
            if name: seqs[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
    seqs[name] = ''.join(buf)
    return seqs
ref, cand = fasta(f'{d}/REF.fa'), fasta(f'{d}/CAND.fa')
recs = []
sample = None
for line in open(f'{d}/gvcf/CAND.g.vcf'):
    if line.startswith('#CHROM'): sample = line.rstrip('\n').split('\t')[9]
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    info = dict(kv.split('=', 1) if '=' in kv else (kv, True) for kv in f[7].split(';'))
    pos = int(f[1]); end = int(info['END']) if 'END' in info else pos + len(f[3]) - 1
    recs.append((f[0], pos, end, f[3], f[4].split(',')[0], f[9].split(':')[0], 'INV' in info))
ok = lambda c: 1 if c else 0
sorted_ok = all(a[0] != b[0] or a[2] < b[1] for a, b in zip(recs, recs[1:]))
refeq = all(r[3] == ref[r[0]][r[1] - 1:r[1] - 1 + len(r[3])] or r[4] == '<NON_REF>' and r[3] == ref[r[0]][r[1] - 1]
            for r in recs)
# rebuild chr1 up to 1,000,000
c1 = [r for r in recs if r[0] == 'chr1' and r[2] <= 1_000_000]
start = c1[0][1]
contig = all(a[2] + 1 == b[1] for a, b in zip(c1, c1[1:]))
out = []
for chrom, pos, end, R, A, gt, inv in c1:
    out.append(ref['chr1'][pos - 1:end] if A == '<NON_REF>' else A)
built = ''.join(out)
exp = cand['CAND_chr1'][start - 1:start - 1 + len(built)]
print(f"GVCF_SAMPLE={ok(sample == 'CAND')}")
print(f"GVCF_SORTED={ok(sorted_ok)}")
print(f"GVCF_REFEQ={ok(refeq)}")
print(f"GVCF_CONTIG={ok(contig and start <= 201)}")
print(f"GVCF_REBUILD={ok(built == exp and len(built) > 900_000)}")
inv_cov = sum(r[2] - r[1] + 1 for r in recs if r[0] == 'chr1' and r[6] and r[1] > 1_000_000 and r[2] <= 1_100_000)
print(f"GVCF_INV={ok(inv_cov >= 95_000)}")
c2cov = sum(min(r[2], 100_000) - r[1] + 1 for r in recs if r[0] == 'chr2' and r[1] <= 100_000)
print(f"GVCF_TRANSLOC_MISSING={ok(c2cov <= 1000)}")
dl = [r for r in recs if r[0] == 'chr3' and len(r[3]) - len(r[4]) > 20000]
print(f"GVCF_LTR_DEL={ok(len(dl) >= 1)}")
