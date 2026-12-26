#!/bin/bash
# Scale stress test (>64 and >256 assemblies): verifies the fixes for:
#   - lift.c pos[64] cap (anchors retained for ALL 99 non-ref assemblies!)
#   - ps4g.c tmp[256] cap (all 280 gametes retained in PS4G/.npy!)
#   - SSA\2 + LIFT\2 mmap loading (-M)
#   - refmap --preset=grits --header and --paf outputs
set -u
cd "$(dirname "$0")"
RB=../ropebwt3
TMP=tmp_scale
PY=${PY:-python3}
rm -rf "$TMP"; mkdir -p "$TMP"
n_pass=0; n_fail=0
check() { if [ "$1" = 1 ]; then echo "ok   - $2"; n_pass=$((n_pass+1)); else echo "FAIL - $2"; n_fail=$((n_fail+1)); fi; }

# 1. 100-taxon pangenome (1 ref + 99 founders, 1000 bp contig with shared anchors + SNPs)
$PY - "$TMP" <<'EOF'
import random, gzip, sys
d = sys.argv[1]
rng = random.Random(12345)
ref = ''.join(rng.choice('ACGT') for _ in range(1000))
seqs = [('REF_chr1', ref)]
for i in range(1, 100):
    s = list(ref)
    # 1 unique SNP in the middle; flanks stay shared so anchors work across all 99 lines
    pos = 400 + (i % 200)
    s[pos] = {'A':'C','C':'G','G':'T','T':'A'}[s[pos]]
    seqs.append((f'F{i:03d}_chr1', ''.join(s)))
with open(f'{d}/pan100.fa', 'w') as f, gzip.open(f'{d}/pan100.fmd.len.gz', 'wt') as lf:
    for nm, s in seqs:
        f.write(f'>{nm}\n{s}\n')
        lf.write(f'{nm}\t{len(s)}\n')
with open(f'{d}/ref100.fa', 'w') as f:
    f.write(f'>REF_chr1\n{ref}\n')
# Query spanning position 50 (shared by all 100 genomes) and position 500 (shared by subset)
with open(f'{d}/q100.fa', 'w') as f:
    f.write(f'>q_shared\n{ref[0:120]}\n')
    f.write(f'>q_var\n{seqs[50][1][430:550]}\n')
EOF

"$RB" build -d -o "$TMP/pan100.fmd" "$TMP/pan100.fa" 2>/dev/null
"$RB" ssa -s4 -o "$TMP/pan100.fmd.ssa" "$TMP/pan100.fmd" 2>/dev/null
"$RB" lift --ref-prefix=REF -k 31 -s 50 -t 2 -o "$TMP/pan100.lift" "$TMP/pan100.fmd" "$TMP/ref100.fa" 2>"$TMP/lift100.log"
check "$([ $? = 0 ] && [ -s "$TMP/pan100.lift" ] && echo 1 || echo 0)" "100-taxon: LIFT\\2 built successfully"

# Verify lift magic is LIFT\2 and SSA magic is SSA\2
check "$($PY -c "
lm=open('$TMP/pan100.lift','rb').read(5)
sm=open('$TMP/pan100.fmd.ssa','rb').read(4)
print(1 if lm==b'LIFT\x02' and sm==b'SSA\x02' else 0)
")" "100-taxon: on-disk formats are LIFT\\2 and SSA\\2"

# Check all 99 non-ref assemblies have lift points (proves pos[64] bug is fixed!)
check "$($PY - "$TMP/pan100.lift" <<'EOF'
import struct, sys
data = open(sys.argv[1], 'rb').read()
n_seq, n_pt = struct.unpack_from('<qq', data, 8)
k, stride, plen, flags, sh = struct.unpack_from('<iiiiQ', data, 24)
off_pos = 48 + ((plen + 7) & ~7)
offs = struct.unpack_from(f'<{n_seq+1}q', data, off_pos)
with_pts = sum(1 for i in range(1, n_seq) if offs[i+1] > offs[i])
print(1 if k == 31 and stride == 50 and with_pts == 99 else 0)
EOF
)" "100-taxon: ALL 99 non-ref assemblies have lift anchors (no 64-cap truncation)"

# refmap -M (mmap on .fmd, .ssa, .lift) + --preset=grits + --header + --ps4g + --npy
"$RB" refmap -M --ref-prefix=REF --lift="$TMP/pan100.lift" --preset=grits --header \
	--ps4g="$TMP/p100.ps4g" --npy="$TMP/p100.npy" -t 2 "$TMP/pan100.fmd" "$TMP/q100.fa" \
	> "$TMP/r100.tsv" 2>"$TMP/r100.log"
check "$([ $? = 0 ] && head -n1 "$TMP/r100.tsv" | grep -q '^qname	qlen	status	' && echo 1 || echo 0)" \
	"100-taxon: refmap -M --preset=grits --header succeeds"
check "$(grep -q '^#.*F099' "$TMP/p100.ps4g" && grep -q '^#TotalUniqueCounts:' "$TMP/p100.ps4g" && echo 1 || echo 0)" \
	"100-taxon: PS4G header includes all gametes through F099"
check "$($PY - "$TMP/p100.ps4g" <<'EOF'
import sys
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if not l.startswith('#') and not l.startswith('gameteSet')]
# q_shared should carry all 100 gametes (0..99)
mx = max(len(r[0].split(',')) for r in rows) if rows else 0
print(1 if mx == 100 else 0)
EOF
)" "100-taxon: shared read retains ALL 100 gametes in PS4G"

# refmap --paf
"$RB" refmap -M --ref-prefix=REF --lift="$TMP/pan100.lift" --paf -t 2 "$TMP/pan100.fmd" "$TMP/q100.fa" > "$TMP/r100.paf" 2>/dev/null
check "$([ "$(wc -l < "$TMP/r100.paf")" -ge 1 ] && awk -F'\t' 'NF<12{bad=1} END{exit bad}' "$TMP/r100.paf" && echo 1 || echo 0)" \
	"100-taxon: refmap --paf emits valid >=12-column PAF"

# 2. 280-taxon test (>256 gameteSet truncation check)
$PY - "$TMP" <<'EOF'
import random, gzip, sys
d = sys.argv[1]
rng = random.Random(54321)
ref = ''.join(rng.choice('ACGT') for _ in range(300))
seqs = [('REF_chr1', ref)] + [(f'T{i:03d}_chr1', ref) for i in range(1, 280)]
with open(f'{d}/pan280.fa', 'w') as f, gzip.open(f'{d}/pan280.fmd.len.gz', 'wt') as lf:
    for nm, s in seqs:
        f.write(f'>{nm}\n{s}\n')
        lf.write(f'{nm}\t{len(s)}\n')
with open(f'{d}/ref280.fa', 'w') as f:
    f.write(f'>REF_chr1\n{ref}\n')
with open(f'{d}/q280.fa', 'w') as f:
    f.write(f'>q_all\n{ref[20:140]}\n')
EOF

"$RB" build -d -o "$TMP/pan280.fmd" "$TMP/pan280.fa" 2>/dev/null
"$RB" ssa -s4 -o "$TMP/pan280.fmd.ssa" "$TMP/pan280.fmd" 2>/dev/null
"$RB" lift --ref-prefix=REF -k 31 -s 50 -t 2 -o "$TMP/pan280.lift" "$TMP/pan280.fmd" "$TMP/ref280.fa" 2>/dev/null
"$RB" refmap -M --ref-prefix=REF --lift="$TMP/pan280.lift" --max-occ=-1 --max-locate=600 \
	--ps4g="$TMP/p280.ps4g" --npy="$TMP/p280.npy" -t 2 "$TMP/pan280.fmd" "$TMP/q280.fa" \
	> "$TMP/r280.tsv" 2>/dev/null
check "$($PY - "$TMP/p280.ps4g" <<'EOF'
import sys
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if not l.startswith('#') and not l.startswith('gameteSet')]
mx = max(len(r[0].split(',')) for r in rows) if rows else 0
print(1 if mx == 280 else 0)
EOF
)" "280-taxon: shared read retains ALL 280 gametes (no 256 truncation)"

echo "scale: $n_pass passed, $n_fail failed"
[ "$n_fail" = 0 ]
