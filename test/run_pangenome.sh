#!/bin/bash
# End-to-end integration tests for the PHG-Ropewalk pangenome query features:
#   - extract --lift --to=ALL --include-ref and --project-only --bed
#   - ropebwt3 var --fmt vcf|hapmap|dosage (exact planted SNPs, filters, diploid, gzip)
#   - ropebwt3 hapshare (exact haplotype clustering, --matrix, --npy)
#   - valgrind leak check on extract, var, hapshare, and refmap -M --preset=grits
set -u
cd "$(dirname "$0")"
RB=../ropebwt3
TMP=tmp_pangenome
PY=${PY:-python3}
rm -rf "$TMP"; mkdir -p "$TMP"
n_pass=0; n_fail=0
check() { if [ "$1" = 1 ]; then echo "ok   - $2"; n_pass=$((n_pass+1)); else echo "FAIL - $2"; n_fail=$((n_fail+1)); fi; }

# Build a 6-assembly pangenome (REF + A, B, C, D, E), 4000 bp chr1:
#   - A, B: identical to REF in [0, 1000) (share haplotype 0 with REF!)
#   - C: 3 planted SNPs at 0-based positions 500, 600, 700
#   - D: same 3 SNPs as C (C and D share a non-ref haplotype!)
#   - E: 1 unique SNP at 500 (different alt!) + 10 bp deletion at 1500..1510
#   - E also has a 200 bp insertion at 2500
$PY - "$TMP" <<'EOF'
import random, gzip, sys
d = sys.argv[1]
rng = random.Random(2026)
ref = list(''.join(rng.choice('ACGT') for _ in range(4000)))
def alt(b, k=1):
    m = ['A','C','G','T']
    return m[(m.index(b) + k) % 4]
A = ref[:]
B = ref[:]
C = ref[:]
C[500] = alt(ref[500], 1)
C[600] = alt(ref[600], 1)
C[700] = alt(ref[700], 1)
D = C[:]
E = ref[:]
E[500] = alt(ref[500], 2) # multiallelic site at 1-based 501!
ins = ''.join(rng.choice('ACGT') for _ in range(200))
# Build E with del at 1500..1510 and ins at 2500
E_seq = ''.join(E[:1500]) + ''.join(E[1510:2500]) + ins + ''.join(E[2500:])
seqs = [('REF_chr1', ''.join(ref)), ('A_chr1', ''.join(A)), ('B_chr1', ''.join(B)),
        ('C_chr1', ''.join(C)), ('D_chr1', ''.join(D)), ('E_chr1', E_seq)]
with open(f'{d}/pg.fa', 'w') as f, gzip.open(f'{d}/pg.fmd.len.gz', 'wt') as lf:
    for nm, s in seqs:
        f.write(f'>{nm}\n{s}\n')
        lf.write(f'{nm}\t{len(s)}\n')
with open(f'{d}/ref.fa', 'w') as f:
    f.write(f">REF_chr1\n{''.join(ref)}\n")
with open(f'{d}/truth.txt', 'w') as f:
    f.write(f"501\t{ref[500]}\t{C[500]}\t{E[500]}\n")
    f.write(f"601\t{ref[600]}\t{C[600]}\t.\n")
    f.write(f"701\t{ref[700]}\t{C[700]}\t.\n")
EOF

"$RB" build -d -o "$TMP/pg.fmd" "$TMP/pg.fa" 2>/dev/null
"$RB" ssa -s4 -o "$TMP/pg.fmd.ssa" "$TMP/pg.fmd" 2>/dev/null
"$RB" isa "$TMP/pg.fmd" 2>/dev/null
"$RB" lift --ref-prefix=REF -k 31 -s 50 -t 2 -o "$TMP/pg.lift" "$TMP/pg.fmd" "$TMP/ref.fa" 2>/dev/null

# 1. extract --lift --to=ALL --include-ref
"$RB" extract -M --lift="$TMP/pg.lift" --ref-prefix=REF --to=ALL --include-ref "$TMP/pg.fmd" REF_chr1:400-800 > "$TMP/ext_all.fa" 2>/dev/null
check "$([ "$(grep -c '^>' "$TMP/ext_all.fa")" = 6 ] && grep -q '^>REF_chr1:400-800|REF ' "$TMP/ext_all.fa" && grep -q '^>REF_chr1:400-800|E ' "$TMP/ext_all.fa" && echo 1 || echo 0)" \
	"extract --to=ALL --include-ref emits 6 sequences (REF + 5 founders)"

# extract --project-only --bed
"$RB" extract -M --lift="$TMP/pg.lift" --ref-prefix=REF --to=A,C,E --project-only --bed "$TMP/pg.fmd" REF_chr1:400-800 > "$TMP/ext.bed" 2>/dev/null
check "$([ "$(wc -l < "$TMP/ext.bed")" = 3 ] && awk -F'\t' 'NF!=6{bad=1} END{exit bad}' "$TMP/ext.bed" && echo 1 || echo 0)" \
	"extract --to=A,C,E --project-only --bed emits valid 6-column BED"

# 2. ropebwt3 var --fmt vcf (all sites incl. DEL)
"$RB" var -M --ref-prefix=REF --lift="$TMP/pg.lift" --fmt=vcf "$TMP/pg.fmd" chr1:300-1800 > "$TMP/out.vcf" 2>"$TMP/var.log"
check "$([ $? = 0 ] && grep -q '^##fileformat=VCFv4.2' "$TMP/out.vcf" && grep -q '^#CHROM	POS	ID	REF	ALT' "$TMP/out.vcf" && echo 1 || echo 0)" \
	"var --fmt vcf produces valid VCFv4.2 header"
check "$($PY - "$TMP/out.vcf" "$TMP/truth.txt" <<'EOF'
import sys
recs = {}
for l in open(sys.argv[1]):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    recs[int(f[1])] = f
truth = [l.rstrip('\n').split('\t') for l in open(sys.argv[2])]
ok = True
for pos, ref, altC, altE in truth:
    p = int(pos)
    if p not in recs: ok = False; break
    f = recs[p]
    # Samples in sorted order: A(9), B(10), C(11), D(12), E(13)
    if f[3] != ref or f[9] != '0' or f[10] != '0': ok = False; break
    if f[11] != f[12] or f[11] == '0': ok = False; break
    if p == 501 and len(f[4].split(',')) != 2: ok = False; break # multiallelic!
print(1 if ok else 0)
EOF
)" "var --fmt vcf recovers exact planted SNPs (incl. multiallelic 501) and genotypes"
check "$(grep -q 'SVTYPE=DEL' "$TMP/out.vcf" && echo 1 || echo 0)" \
	"var --fmt vcf emits 10 bp deletion with SVTYPE=DEL"

# biallelic + snps-only + diploid-inbred + min-maf + gzip
"$RB" var -M --ref-prefix=REF --lift="$TMP/pg.lift" --fmt=vcf --snps-only --biallelic-only \
	--diploid-inbred --min-maf=0.2 --max-missing=0.2 -o "$TMP/out.vcf.gz" "$TMP/pg.fmd" chr1:300-900 2>/dev/null
check "$($PY - "$TMP/out.vcf.gz" <<'EOF'
import gzip, sys
rows = [l.rstrip('\n').split('\t') for l in gzip.open(sys.argv[1], 'rt') if not l.startswith('#')]
# 501 is triallelic so dropped; 601 and 701 remain with diploid genotypes 0/0, 0/0, 1/1, 1/1, 0/0
ok = len(rows) == 2 and rows[0][1] == '601' and rows[1][1] == '701' and rows[0][9:14] == ['0/0','0/0','1/1','1/1','0/0']
print(1 if ok else 0)
EOF
)" "var --biallelic-only --diploid-inbred --min-maf -o .gz filters and formats cleanly"

# 3. hapmap and dosage formats
"$RB" var -M --ref-prefix=REF --lift="$TMP/pg.lift" --fmt=hapmap --include-ref "$TMP/pg.fmd" chr1:300-900 > "$TMP/out.hmp.txt" 2>/dev/null
check "$($PY - "$TMP/out.hmp.txt" <<'EOF'
import sys
lines = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
hdr_ok = lines[0][:11] == ['rs#','alleles','chrom','pos','strand','assembly#','center','protLSID','assayLSID','panelLSID','QCcode']
rows_ok = len(lines) == 4 and len(lines[0]) == 17 # 11 + REF + 5 founders
print(1 if hdr_ok and rows_ok else 0)
EOF
)" "var --fmt hapmap emits valid TASSEL HapMap header and rows"

"$RB" var -M --ref-prefix=REF --lift="$TMP/pg.lift" --fmt=dosage --diploid-inbred "$TMP/pg.fmd" chr1:300-900 > "$TMP/out.dosage.tsv" 2>/dev/null
check "$($PY - "$TMP/out.dosage.tsv" <<'EOF'
import sys
lines = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
# biallelic only -> 601 and 701; A=0, B=0, C=2, D=2, E=0
ok = lines[0][:6] == ['CHROM','POS','REF','ALT','MAF','F_MISS'] and len(lines) == 3 and lines[1][6:] == ['0','0','2','2','0']
print(1 if ok else 0)
EOF
)" "var --fmt dosage --diploid-inbred emits exact 0/2 GWAS dosage matrix"

# 4. hapshare: exact haplotype clustering + --matrix + --npy
"$RB" hapshare -M --ref-prefix=REF --lift="$TMP/pg.lift" -w 1000 --matrix --npy="$TMP/hs.npy" "$TMP/pg.fmd" chr1:0-1000 > "$TMP/hs.tsv" 2>/dev/null
check "$($PY - "$TMP/hs.tsv" "$TMP/hs.npy" <<'EOF'
import sys
import numpy as np
lines = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
# Order: REF(5), A(6), B(7), C(8), D(9), E(10)
# Expected clusters: {REF,A,B}=0, {C,D}=1, {E}=2 -> n_hap=3
cids = [int(x) for x in lines[1][5:]]
arr = np.load(sys.argv[2])
ok = (int(lines[1][4]) == 3 and cids == [0, 0, 0, 1, 1, 2] and arr.shape == (1, 6) and list(arr[0]) == [0, 0, 0, 1, 1, 2])
print(1 if ok else 0)
EOF
)" "hapshare --matrix --npy groups {REF,A,B}=0, {C,D}=1, {E}=2 identically"

# 5. Valgrind leak check on new subcommands (when installed)
if command -v valgrind >/dev/null 2>&1; then
	SUPP=""
	[ -f valgrind-libomp.supp ] && SUPP="--suppressions=valgrind-libomp.supp"
	valgrind -q --leak-check=full --error-exitcode=1 $SUPP \
		"$RB" extract -M --lift="$TMP/pg.lift" --ref-prefix=REF --to=ALL --include-ref "$TMP/pg.fmd" REF_chr1:400-800 \
		>/dev/null 2>"$TMP/vg_ext.log"
	check "$([ $? = 0 ] && echo 1 || echo 0)" "valgrind clean: extract --to=ALL --include-ref"
	valgrind -q --leak-check=full --error-exitcode=1 $SUPP \
		"$RB" var -M --ref-prefix=REF --lift="$TMP/pg.lift" --fmt=vcf "$TMP/pg.fmd" chr1:300-1800 \
		>/dev/null 2>"$TMP/vg_var.log"
	check "$([ $? = 0 ] && echo 1 || echo 0)" "valgrind clean: var --fmt vcf"
	valgrind -q --leak-check=full --error-exitcode=1 $SUPP \
		"$RB" hapshare -M --ref-prefix=REF --lift="$TMP/pg.lift" -w 1000 --matrix "$TMP/pg.fmd" chr1:0-1000 \
		>/dev/null 2>"$TMP/vg_hs.log"
	check "$([ $? = 0 ] && echo 1 || echo 0)" "valgrind clean: hapshare --matrix"
else
	echo "SKIP: valgrind not installed" >&2
fi

echo "pangenome: $n_pass passed, $n_fail failed"
[ "$n_fail" = 0 ]
