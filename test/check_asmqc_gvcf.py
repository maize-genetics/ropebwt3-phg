#!/usr/bin/env python3
"""Checks `asmqc-fa --gvcf` output on the make_asmqc_fixture.py pair (used by run_asmqc.sh).

Rebuilds the assembly from REF + the gVCF records over the syntenic, forward part of REF chr1
[first covered base, 1,000,000) -- SNPs, 3 bp indels, the 3 kb replacement, the 5 kb insertion, the
20 kb deletion -- and requires it to equal the matching stretch of CAND chr1 exactly. Also checks
coverage rules: records sorted and non-overlapping, every record's REF equals the reference, the
inverted block is covered and flagged INV, the translocated 100 kb of chr2 is left uncovered, and
the deleted part of the chr3 LTR element is a deletion. Assembly coordinates: for every record the
assembly sequence ASM_Start..ASM_End of CAND_<ASM_Chr> (1-based, read in reference orientation, i.e.
reverse-complemented with ASM_Start > ASM_End on the '-' strand) must equal the record's assembly
allele -- the reference bases POS..END for a reference block, ALT otherwise (a deletion's ALT is its
anchor base, so ASM_Start == ASM_End there); records flagged ASM_NONCONTIG are exempt (their span is
declared unusable) and counted. Prints KEY=0/1 lines for the shell test.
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
comp = str.maketrans('ACGTN', 'TGCAN')
asm_n = {'+': 0, '-': 0, 'ins': 0, 'del': 0, 'snp': 0}
asm_bad, asm_nc, hdr_keys = 0, 0, set()
for line in open(f'{d}/gvcf/CAND.g.vcf'):
    if line.startswith('#CHROM'): sample = line.rstrip('\n').split('\t')[9]
    if line.startswith('##INFO=<ID='): hdr_keys.add(line[11:].split(',')[0])
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    info = dict(kv.split('=', 1) if '=' in kv else (kv, True) for kv in f[7].split(';'))
    pos = int(f[1]); end = int(info['END']) if 'END' in info else pos + len(f[3]) - 1
    recs.append((f[0], pos, end, f[3], f[4].split(',')[0], f[9].split(':')[0], 'INV' in info))
    try: # assembly coordinates
        a1, a2, st, alt = int(info['ASM_Start']), int(info['ASM_End']), info['ASM_Strand'], f[4].split(',')[0]
        aseq = cand['CAND_' + info['ASM_Chr']]
        want = ref[f[0]][pos - 1:end] if alt == '<NON_REF>' else alt
        got = aseq[a1 - 1:a2] if st == '+' else aseq[a2 - 1:a1][::-1].translate(comp)
        if 'ASM_NONCONTIG' in info: asm_nc += 1
        elif got != want or (a1 > a2) != (st == '-' and len(want) > 1): asm_bad += 1
        asm_n[st] += 1
        if alt != '<NON_REF>': asm_n['ins' if len(alt) > len(f[3]) else 'del' if len(alt) < len(f[3]) else 'snp'] += 1
    except (KeyError, ValueError): asm_bad += 1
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
print(f"GVCF_ASMPOS_HDR={ok({'ASM_Start', 'ASM_End', 'ASM_NONCONTIG'} <= hdr_keys)}")
print(f"GVCF_ASMPOS={ok(asm_bad == 0 and asm_n['+'] > 1000 and asm_n['-'] >= 1 and min(asm_n['ins'], asm_n['del'], asm_n['snp']) >= 5)}")
print(f"asm coordinates: {asm_bad} bad, {asm_nc} flagged ASM_NONCONTIG; records {asm_n}", file=sys.stderr)
