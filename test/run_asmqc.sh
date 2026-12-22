#!/bin/bash
# End-to-end test for `ropebwt3 asmqc` (lift mode) and `ropebwt3 asmqc-fa` (FASTA mode) on a synthetic
# reference/assembly pair with planted events at known positions (test/make_asmqc_fixture.py):
# SNPs, small indels, a replacement, a large insertion and deletion, an inversion, a translocation,
# and a solo LTR against a full LTR element. Also smoke-tests scripts/asmqc_summary.py.
#
# Run via `make test` from the repository root, or `cd test && ./run_asmqc.sh` after `make`.
set -u
cd "$(dirname "$0")"
RB=../ropebwt3
TMP=tmp_asmqc
PY=${PY:-python3}
rm -rf "$TMP"; mkdir -p "$TMP"
n_pass=0; n_fail=0
check() { if [ "$1" = 1 ]; then echo "ok   - $2"; n_pass=$((n_pass+1)); else echo "FAIL - $2"; n_fail=$((n_fail+1)); fi; }

$PY make_asmqc_fixture.py "$TMP" || { echo "FAIL: fixture"; exit 1; }

# ---- FASTA mode ----
"$RB" asmqc-fa -t 2 --variants "$TMP/var.tsv" --chains "$TMP/chains.tsv" "$TMP/REF.fa" "$TMP/CAND.fa" > "$TMP/fa.tsv" 2> "$TMP/fa.log" \
	|| { echo "FAIL: asmqc-fa exited non-zero"; cat "$TMP/fa.log" >&2; exit 1; }

eval "$($PY - "$TMP" <<'EOF'
import csv, sys, bisect
d = sys.argv[1]
rows = {r['chrom']: r for r in csv.DictReader(open(f'{d}/fa.tsv'), delimiter='\t')}
truth = [l.rstrip('\n').split('\t') for l in open(f'{d}/truth.tsv')]
var = [l.rstrip('\n').split('\t') for l in open(f'{d}/var.tsv') if not l.startswith('#')]
snp1 = {int(v[2]) for v in var if v[1] == 'REF_chr1' and v[3] == 'SNP'}
t_snp = {int(t[2]) for t in truth if t[0] == 'SNP'}
called = {p for p in snp1 if p <= 400000}
ok = lambda c: 1 if c else 0
def near(typ, pos, length, tol_pos=50, tol_len=100):
    for v in var:
        if v[1] == 'REF_chr1' or v[1] == 'REF_chr3':
            if v[3] == typ and abs(int(v[2]) - pos) <= tol_pos:
                L = int(v[4]) if typ in ('DEL', 'REP') else int(v[5])
                if abs(L - length) <= tol_len: return 1
    return 0
small = [t for t in truth if t[0] in ('INS3', 'DEL3')]
found = sum(1 for t in small if any(v[3] == ('INS' if t[0] == 'INS3' else 'DEL') and v[1] == 'REF_chr1'
                                    and abs(int(v[2]) - int(t[2])) <= 5 for v in var))
c1, c2, c3 = rows['REF_chr1'], rows['REF_chr2'], rows['REF_chr3']
snp3 = sum(1 for v in var if v[1] == 'REF_chr3' and v[3] == 'SNP' and 60000 < int(v[2]) <= 61600)
print(f"SNP_RECALL={ok(len(called & t_snp) >= 0.99 * len(t_snp))}")
print(f"SNP_FP={ok(len(called - t_snp) <= 2)}")
print(f"SMALL_INDELS={ok(found >= 17)}")
print(f"REP={ok(near('REP', 700001, 3000))}")
print(f"INS5K={ok(near('INS', 800001, 5000))}")
print(f"DEL20K={ok(near('DEL', 900001, 20000))}")
print(f"INV={ok(abs(int(c1['inv_bp']) - 100000) <= 5000)}")
print(f"TRANSLOC={ok(abs(int(c2['other_chr_bp']) - 100000) <= 5000)}")
print(f"SOLO_LTR={ok((near('DEL', 60001 + 1500, 28500, tol_pos=200, tol_len=300) or near('REP', 60001 + 1500, 28500, tol_pos=200, tol_len=300)) and 100 <= snp3 <= 200)}")
print(f"N_SNP_COL={ok(int(c1['numSNPs']) == len(snp1))}")
EOF
)"
check "$SNP_RECALL" "asmqc-fa recovers >= 99% of planted SNP positions"
check "$SNP_FP" "asmqc-fa: at most 2 false SNPs in the SNP block"
check "$SMALL_INDELS" "asmqc-fa: >= 17 of 19 planted 3 bp indels at the right place"
check "$REP" "asmqc-fa: 3 kb replacement reported as REP 3000/3000 at 700,001"
check "$INS5K" "asmqc-fa: 5 kb insertion at 800,001"
check "$DEL20K" "asmqc-fa: 20 kb deletion at 900,001"
check "$INV" "asmqc-fa: ~100 kb inverted on chr1"
check "$TRANSLOC" "asmqc-fa: ~100 kb of chr2 on another chromosome"
check "$SOLO_LTR" "asmqc-fa: solo LTR aligned (100-200 SNPs), the other ~28.5 kb of the element deleted/replaced"
check "$N_SNP_COL" "asmqc-fa: numSNPs column equals the --variants SNP count"

# ---- names: '_' in the file name and in the headers (GEMS_0219.fasta, >GEMS_0219_chr1): taxon GEMS-0219, label chr1 ----
sed 's/^>CAND_/>GEMS_0219_/' "$TMP/CAND.fa" > "$TMP/GEMS_0219.fasta"
"$RB" asmqc-fa -t 2 "$TMP/REF.fa" "$TMP/GEMS_0219.fasta" > "$TMP/us.tsv" 2> "$TMP/us.log"
check "$( [ $? = 0 ] && awk -F'\t' 'NR>1 && $1!="GEMS-0219"{bad=1} END{exit bad}' "$TMP/us.tsv" && cmp -s <(cut -f2- "$TMP/us.tsv") <(cut -f2- "$TMP/fa.tsv") && echo 1 || echo 0 )" \
	"asmqc-fa: '_' in file name and header prefix (GEMS_0219) gives the same QC as CAND"

# ---- --ref-name with '_' (B73_v5 style): becomes REF-v5 with a warning; QC unchanged, with or without the prefix in the headers ----
sed 's/^>/>REF_v5_/' "$TMP/REF.fa" > "$TMP/REFv5.fa"
"$RB" asmqc-fa -t 2 --ref-name REF_v5 "$TMP/REF.fa" "$TMP/CAND.fa" > "$TMP/rn1.tsv" 2> "$TMP/rn1.log"
"$RB" asmqc-fa -t 2 --ref-name REF_v5 "$TMP/REFv5.fa" "$TMP/CAND.fa" > "$TMP/rn2.tsv" 2> "$TMP/rn2.log"
check "$( grep -q "using 'REF-v5'" "$TMP/rn1.log" && sed 's/^\(CAND\tREF\)-v5_/\1_/' "$TMP/rn1.tsv" | cmp -s - "$TMP/fa.tsv" \
	&& cmp -s "$TMP/rn1.tsv" "$TMP/rn2.tsv" && echo 1 || echo 0 )" "asmqc-fa --ref-name REF_v5: sanitised to REF-v5 (warned), same QC as the default name"

# ---- chromosome names that match nothing (CAND_ctgN): stdout unchanged in kind, but a warning on stderr ----
sed 's/^>CAND_chr/>CAND_ctg/' "$TMP/CAND.fa" > "$TMP/CTG.fa"
"$RB" asmqc-fa -t 2 "$TMP/REF.fa" "$TMP/CTG.fa" > "$TMP/ctg.tsv" 2> "$TMP/ctg.log"
check "$( grep -q "CTG: 0 bp in same-chromosome chains" "$TMP/ctg.log" && ! grep -q "same-chromosome chains" "$TMP/fa.log" && echo 1 || echo 0 )" \
	"asmqc-fa: warns when an assembly has no same-chromosome chains but many elsewhere (and not otherwise)"

# ---- FASTA mode, --gvcf ----
mkdir -p "$TMP/gvcf"
"$RB" asmqc-fa -t 2 --gvcf "$TMP/gvcf" "$TMP/REF.fa" "$TMP/CAND.fa" > "$TMP/fa2.tsv" 2> "$TMP/gvcf.log" \
	|| { echo "FAIL: asmqc-fa --gvcf exited non-zero"; cat "$TMP/gvcf.log" >&2; exit 1; }
check "$(cmp -s "$TMP/fa.tsv" "$TMP/fa2.tsv" && echo 1 || echo 0)" "asmqc-fa --gvcf: QC table unchanged by --gvcf"
eval "$($PY check_asmqc_gvcf.py "$TMP")"
check "$GVCF_SAMPLE" "gvcf: sample column named after the assembly taxon"
check "$GVCF_SORTED" "gvcf: records sorted and non-overlapping"
check "$GVCF_REFEQ" "gvcf: every REF matches the reference"
check "$GVCF_CONTIG" "gvcf: chr1 covered without holes from the first anchor to the inversion"
check "$GVCF_REBUILD" "gvcf: REF + records rebuild CAND chr1 exactly (SNPs, 3 bp indels, replacement, 5 kb ins, 20 kb del)"
check "$GVCF_INV" "gvcf: the inverted 100 kb is covered and flagged INV"
check "$GVCF_TRANSLOC_MISSING" "gvcf: the translocated 100 kb of chr2 is left uncovered (missing)"
check "$GVCF_LTR_DEL" "gvcf: the deleted part of the chr3 LTR element is a deletion record"
check "$GVCF_ASMPOS_HDR" "gvcf: ASM_Start / ASM_End / ASM_NONCONTIG declared in the header"
check "$GVCF_ASMPOS" "gvcf: ASM_Start..ASM_End of every record (both strands; blocks, SNPs, indels, replacements) is the record's assembly allele in CAND"
if command -v bcftools >/dev/null 2>&1; then
	check "$(bcftools view -H "$TMP/gvcf/CAND.g.vcf" 2>/dev/null | wc -l | awk '{print ($1 > 1000)}')" "gvcf: bcftools parses it"
fi

# ---- SNP-run screen batch driver: a failed line must not look complete ----
PS=../scripts/genic-prescreen
mkdir -p "$TMP/rl"
echo CAND > "$TMP/rl/lines.txt"
ASMQC_DIR="$TMP/gvcf" PYTHON=false "$PS/run_lines.sh" "$TMP/rl/lines.txt" "$TMP/rl/out" > "$TMP/rl/fail.log" 2>&1; rc=$?
check "$( [ $rc != 0 ] && [ ! -e "$TMP/rl/out/CAND.done" ] && grep -qx CAND "$TMP/rl/out/failed.txt" && echo 1 || echo 0 )" \
	"run_lines.sh: a failed line exits non-zero, writes no .done file and is listed in failed.txt"
check "$( (. "$PS/portable.sh"; GNU_TIME=""; [ "$(timev -o /dev/null echo x)" = x ] && [ "$(printf 'a b\nc\n' | xargs_lines -n 1 echo | wc -l)" = 2 ]) && echo 1 || echo 0 )" \
	"portable.sh: timev runs the command without GNU time; xargs_lines splits on newlines only"
if command -v bcftools >/dev/null 2>&1 && $PY -c 'import numpy' 2>/dev/null; then
	bcftools view -Oz -o "$TMP/rl/CAND.g.vcf.gz" "$TMP/gvcf/CAND.g.vcf" 2>/dev/null && bcftools index -f "$TMP/rl/CAND.g.vcf.gz"
	ASMQC_DIR="$TMP/rl" PYTHON=$PY "$PS/run_lines.sh" "$TMP/rl/lines.txt" "$TMP/rl/out" > "$TMP/rl/ok.log" 2>&1; rc=$?
	check "$( [ $rc = 0 ] && [ -s "$TMP/rl/out/CAND.done" ] && [ ! -e "$TMP/rl/out/failed.txt" ] && echo 1 || echo 0 )" \
		"run_lines.sh: rerunning after a failure processes the line and exits 0"
	check "$(awk -F'\t' '$1 ~ /chr1$/ && $2 >= 699990 && $2 <= 700010 && $3 >= 702990 && $3 <= 703010 {print $4}' "$TMP/rl/out/CAND.intervals.tsv" | grep -c '^replacement_similar_length$' | awk '{print ($1 == 1)}')" \
		"genic_prescreen.py: the 3 kb replacement (written as insertion then deletion) is one replacement, not a deletion"
fi

# ---- lift mode: build a two-genome index, lift, asmqc ----
sed 's/^>/>REF_/' "$TMP/REF.fa" > "$TMP/REFp.fa"
cat "$TMP/REFp.fa" "$TMP/CAND.fa" > "$TMP/pair.fa"
"$RB" build -d -o "$TMP/pair.fmd" "$TMP/pair.fa" >/dev/null 2>"$TMP/build.log" || { echo "FAIL: build"; cat "$TMP/build.log" >&2; exit 1; }
"$RB" ssa -s8 -o "$TMP/pair.fmd.ssa" "$TMP/pair.fmd" >/dev/null 2>"$TMP/ssa.log" || { echo "FAIL: ssa"; exit 1; }
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n"\t"l}' "$TMP/pair.fa" | gzip > "$TMP/pair.fmd.len.gz"
"$RB" lift --ref-prefix=REF -k 100 -s 200 -t 2 -o "$TMP/pair.lift" "$TMP/pair.fmd" "$TMP/REFp.fa" >/dev/null 2>"$TMP/lift.log" || { echo "FAIL: lift"; cat "$TMP/lift.log" >&2; exit 1; }
"$RB" asmqc --ref-prefix=REF -k 100 -s 200 -t 2 "$TMP/pair.lift" "$TMP/pair.fmd.len.gz" > "$TMP/lift.tsv" 2>"$TMP/asmqc.log" || { echo "FAIL: asmqc"; cat "$TMP/asmqc.log" >&2; exit 1; }

# ---- asmqc-idx: the same calls with the sequences pulled from the index (entry points derived from the .ssa) ----
mkdir -p "$TMP/gvcf_idx"
"$RB" asmqc-idx --ref-prefix=REF -t 2 --gvcf "$TMP/gvcf_idx" "$TMP/pair.fmd" > "$TMP/idx.tsv" 2> "$TMP/idx.log" \
	|| { echo "FAIL: asmqc-idx exited non-zero"; cat "$TMP/idx.log" >&2; exit 1; }
check "$(cmp -s "$TMP/gvcf/CAND.g.vcf" "$TMP/gvcf_idx/CAND.g.vcf" && echo 1 || echo 0)" "asmqc-idx: gVCF byte-identical to asmqc-fa on the FASTAs"
check "$(cmp -s "$TMP/fa.tsv" "$TMP/idx.tsv" && echo 1 || echo 0)" "asmqc-idx: QC table identical to asmqc-fa"
"$RB" asmqc-idx --ref-prefix=REF -t 2 "$TMP/pair.fmd" NOSUCH > /dev/null 2>&1
check "$( [ $? != 0 ] && echo 1 || echo 0)" "asmqc-idx: an unknown taxon is an error"
"$RB" asmqc-idx --ref-prefix=REF_v5 -t 2 "$TMP/pair.fmd" > /dev/null 2> "$TMP/idx_us.log"
r1=$?
"$RB" asmqc-idx --ref-prefix=REF -t 2 "$TMP/pair.fmd" CAND_chr1 > /dev/null 2>> "$TMP/idx_us.log"
r2=$?
check "$( [ $r1 != 0 ] && [ $r2 != 0 ] && [ "$(grep -c "contains '_'" "$TMP/idx_us.log")" = 2 ] && echo 1 || echo 0)" \
	"asmqc-idx: a --ref-prefix or taxon containing '_' is an error (taxon = name up to the first '_')"

# ---- --homology: off by default; through asmqc-fa and asmqc-idx alike; unrelated replacements untouched ----
mkdir -p "$TMP/gvcf_h" "$TMP/gvcf_hidx"
"$RB" asmqc-fa -t 2 --homology --gvcf "$TMP/gvcf_h" "$TMP/REF.fa" "$TMP/CAND.fa" > /dev/null 2> "$TMP/h.log" || { echo "FAIL: --homology"; exit 1; }
"$RB" asmqc-idx --ref-prefix=REF -t 2 --homology --gvcf "$TMP/gvcf_hidx" "$TMP/pair.fmd" > /dev/null 2>> "$TMP/h.log" || { echo "FAIL: asmqc-idx --homology"; exit 1; }
check "$(cmp -s "$TMP/gvcf_h/CAND.g.vcf" "$TMP/gvcf_hidx/CAND.g.vcf" && echo 1 || echo 0)" "--homology: asmqc-idx and asmqc-fa identical"
check "$($PY - "$TMP" <<'EOF2'
import sys
d = sys.argv[1]
def dels(fn):
    n = 0
    for l in open(fn):
        if l[0] == '#': continue
        f = l.split('\t'); a = f[4].split(',')[0]
        if f[0] == 'chr1' and len(f[3]) > len(a) and 699000 <= int(f[1]) <= 703100: n += len(f[3]) - 1
    return n
print(1 if dels(f'{d}/gvcf_h/CAND.g.vcf') >= 2900 and dels(f'{d}/gvcf_h/CAND.g.vcf') == dels(f'{d}/gvcf/CAND.g.vcf') else 0)
EOF2
)" "--homology: the unrelated 3 kb replacement stays deleted (same as default)"
$PY make_homology_fixture.py "$TMP/hfx" && mkdir -p "$TMP/hfx/g0" "$TMP/hfx/g1"
"$RB" asmqc-fa -t 2 --gvcf "$TMP/hfx/g0" "$TMP/hfx/HREF.fa" "$TMP/hfx/HCAND.fa" > /dev/null 2>&1
"$RB" asmqc-fa -t 2 --homology --gvcf "$TMP/hfx/g1" "$TMP/hfx/HREF.fa" "$TMP/hfx/HCAND.fa" > /dev/null 2>&1
check "$($PY - "$TMP/hfx" <<'EOF2'
import sys
d = sys.argv[1]
def cnt(fn, a, b):
    st = {'ref': 0, 'snp': 0, 'del': 0}
    for l in open(fn):
        if l[0] == '#': continue
        f = l.split('\t'); p = int(f[1]); al = f[4].split(',')[0]
        if al == '<NON_REF>':
            e = int(f[7].split('END=')[1].split(';')[0]); st['ref'] += max(0, min(e, b) - max(p, a) + 1)
        elif len(f[3]) == 1 and len(al) == 1 and a <= p <= b: st['snp'] += 1
        elif len(f[3]) > len(al): st['del'] += max(0, min(p + len(f[3]) - 1, b) - max(p + 1, a) + 1)
    return st
t = {int(l) for l in open(f'{d}/htruth.tsv')}
h, u = cnt(f'{d}/g1/HCAND.g.vcf', 102001, 106000), cnt(f'{d}/g1/HCAND.g.vcf', 200001, 203000)
print(1 if h['ref'] + h['snp'] >= 3800 and abs(h['snp'] - len(t)) <= 0.1 * len(t) and u['del'] == 3000 and u['ref'] == 0 else 0)
EOF2
)" "--homology fixture: repeat-rich diverged block between unrelated flanks aligned, unrelated 3 kb block not aligned"
# experimental env switches are read once with atoi: QA_HOMO=1 == --homology, QA_HOMO=0 / QA_REALN=0 == unset
mkdir -p "$TMP/hfx/e1" "$TMP/hfx/e0"
QA_HOMO=1 "$RB" asmqc-fa -t 2 --gvcf "$TMP/hfx/e1" "$TMP/hfx/HREF.fa" "$TMP/hfx/HCAND.fa" > /dev/null 2> "$TMP/hfx/e1.log"
QA_HOMO=0 QA_REALN=0 QA_NOSPLITREP=0 QA_GAPGLOBAL=0 "$RB" asmqc-fa -t 2 --gvcf "$TMP/hfx/e0" "$TMP/hfx/HREF.fa" "$TMP/hfx/HCAND.fa" > /dev/null 2> "$TMP/hfx/e0.log"
check "$(grep -q 'homology rescue:' "$TMP/hfx/e1.log" && ! grep -q 'homology rescue:' "$TMP/hfx/e0.log" \
	&& cmp -s "$TMP/hfx/e1/HCAND.g.vcf" "$TMP/hfx/g1/HCAND.g.vcf" && cmp -s "$TMP/hfx/e0/HCAND.g.vcf" "$TMP/hfx/g0/HCAND.g.vcf" \
	&& echo 1 || echo 0)" "env: QA_HOMO=1 turns homology on (same gVCF as --homology); QA_HOMO=0, QA_REALN=0 etc. equal unset"
eval "$($PY - "$TMP" <<'EOF'
import csv, sys
r = {x['chrom']: x for x in csv.DictReader(open(f'{sys.argv[1]}/lift.tsv'), delimiter='\t')}
f = {x['chrom']: x for x in csv.DictReader(open(f'{sys.argv[1]}/fa.tsv'), delimiter='\t')}
print(f"LIFT_MAPPED={1 if abs(float(r['REF_chr2']['frac_mapped']) - 500000/600000) < 0.02 else 0}")
print(f"LIFT_AGREES={1 if all(abs(float(r[c]['frac_mapped']) - float(f[c]['frac_mapped'])) < 0.01 for c in ('REF_chr1','REF_chr2','REF_chr3')) else 0}")
EOF
)"
check "$LIFT_MAPPED" "asmqc (lift mode): chr2 mapped fraction ~5/6 after the 100 kb translocation"
sed 's/^>/>REF_v5_/' "$TMP/REF.fa" | cat - "$TMP/CAND.fa" > "$TMP/pv5.fa"
"$RB" build -d -o "$TMP/pv5.fmd" "$TMP/pv5.fa" >/dev/null 2>&1 && "$RB" ssa -s8 -o "$TMP/pv5.fmd.ssa" "$TMP/pv5.fmd" >/dev/null 2>&1
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n"\t"l}' "$TMP/pv5.fa" | gzip > "$TMP/pv5.fmd.len.gz"
"$RB" lift --ref-prefix=REF_v5 -k 100 -s 200 -t 2 -o "$TMP/pv5.lift" "$TMP/pv5.fmd" <(sed 's/^>/>REF_v5_/' "$TMP/REF.fa") >/dev/null 2>&1
"$RB" asmqc --ref-prefix=REF_v5 -k 100 -s 200 -t 2 "$TMP/pv5.lift" "$TMP/pv5.fmd.len.gz" > "$TMP/pv5.tsv" 2> "$TMP/pv5.log"
check "$(grep -q "ref-prefix 'REF_v5' contains '_'" "$TMP/pv5.log" && echo 1 || echo 0)" "asmqc --ref-prefix REF_v5 (taxon with '_'): warns that chromosomes cannot match"
check "$LIFT_AGREES" "asmqc (lift mode) and asmqc-fa agree on mapped fractions (within 1%)"

# ---- summary script ----
$PY ../scripts/asmqc_summary.py --qc "$TMP/fa.tsv" --chains "$TMP/chains.tsv" --out-tsv "$TMP/summary.tsv" --out-json "$TMP/summary.json" 2>"$TMP/summary.log"
check "$( [ $? = 0 ] && grep -q 'chr2: only 83.3% of B73 in syntenic chains' "$TMP/summary.tsv" && echo 1 || echo 0 )" "asmqc_summary.py runs and flags chr2 (83.3% mapped after the translocation)"

# reference with bare chromosome numbers (>1, >2, >3): same flags as chrN; unrecognised names are reported, not "clean"
sed 's/^>chr/>/' "$TMP/REF.fa" > "$TMP/REFn.fa"
"$RB" asmqc-fa -t 2 "$TMP/REFn.fa" "$TMP/CAND.fa" > "$TMP/num.tsv" 2>/dev/null
$PY ../scripts/asmqc_summary.py --qc "$TMP/num.tsv" --out-tsv "$TMP/num.summary.tsv" 2>/dev/null
check "$(grep -q 'chr2: only 83.3% of B73 in syntenic chains' "$TMP/num.summary.tsv" && echo 1 || echo 0)" "asmqc_summary.py: bare-number reference chromosomes (REFn_2) are parsed"
sed 's/^>chr/>ctg/' "$TMP/REF.fa" > "$TMP/REFc.fa"
"$RB" asmqc-fa -t 2 "$TMP/REFc.fa" "$TMP/CAND.fa" > "$TMP/ctgref.tsv" 2>/dev/null
$PY ../scripts/asmqc_summary.py --qc "$TMP/ctgref.tsv" --out-tsv "$TMP/ctgref.summary.tsv" 2>"$TMP/ctgref.summary.log"
check "$(grep -q 'no numbered reference chromosome' "$TMP/ctgref.summary.log" && grep -q 'CHECK: no numbered chromosome names' "$TMP/ctgref.summary.tsv" && echo 1 || echo 0)" \
	"asmqc_summary.py: reference without numbered chromosomes is a CHECK with a warning, not 'clean'"
check "$($PY -m doctest ../scripts/asmqc_summary.py && $PY -m doctest ../scripts/asmqc_vs_anchorwave.py && echo 1 || echo 0)" "chrom_num doctests (both scripts)"

echo "asmqc: $n_pass passed, $n_fail failed"
[ "$n_fail" = 0 ]
