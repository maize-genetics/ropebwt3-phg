#!/usr/bin/env python3
"""Fixture for asmqc --homology (test/run_asmqc.sh): REF chr1 (300 kb) vs CAND chr1 with
  H: [102,000, 106,000) a repeat-rich block (10 tandem ~1%-diverged copies of a 400 bp unit), flanked in REF by unrelated
     2 kb / 1.5 kb segments, that CAND carries as a ~10%-diverged copy (substitutions + small indels) flanked by
     different unrelated 3 kb / 1 kb segments: the whole gap is a replacement by default; with --homology H is aligned
  U: [200,000, 203,000) replaced in CAND by an unrelated 3 kb sequence                  -> must stay a replacement
Writes <out>/HREF.fa, <out>/HCAND.fa, <out>/htruth.tsv (planted SNP positions in H, 1-based)."""
import os, random, sys
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
rng = random.Random(20261130)
def rnd(n): return ''.join(rng.choice('ACGT') for _ in range(n))
def sub(c): return rng.choice([b for b in 'ACGT' if b != c])
unit = rnd(400)
H = ''.join(''.join(sub(b) if rng.random() < 0.01 else b for b in unit) for _ in range(10))
ref = rnd(100000) + rnd(2000) + H + rnd(1500) + rnd(92500) + rnd(3000) + rnd(97000)
# CAND: H diverged ~10% (8% substitutions + 1-3 bp indels every ~150 bp)
hc, snps = [], []
i = 0
while i < len(H):
    r = rng.random()
    if r < 0.08: hc.append(sub(H[i])); snps.append(102000 + i + 1); i += 1
    elif r < 0.08 + 1 / 300: hc.append(rnd(rng.randint(1, 3))); hc.append(H[i]); i += 1
    elif r < 0.08 + 2 / 300: i += rng.randint(1, 3)
    else: hc.append(H[i]); i += 1
cand = ref[:100000] + rnd(3000) + ''.join(hc) + rnd(1000) + ref[107500:200000] + rnd(3000) + ref[203000:]
def wfa(fn, name, s):
    with open(fn, 'w') as f:
        f.write(f'>{name}\n')
        for j in range(0, len(s), 100): f.write(s[j:j + 100] + '\n')
wfa(f'{out}/HREF.fa', 'chr1', ref); wfa(f'{out}/HCAND.fa', 'HCAND_chr1', cand)
with open(f'{out}/htruth.tsv', 'w') as f:
    for p in snps: f.write(f'{p}\n')
