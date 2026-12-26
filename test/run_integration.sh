#!/bin/bash
# End-to-end integration test for `ropebwt3 refmap`, including the new
# --ps4g/--npy/--label-bed outputs. Builds a tiny synthetic pangenome index
# (docs/examples/pangenome.fa) and checks refmap's output against values
# captured from a known-good run; see docs/examples/refmap.out for the
# original (pre-PS4G) golden output this reuses.
#
# Run via `make test` from the repository root, or directly as
# `cd test && ./run_integration.sh` after `make` has built ../ropebwt3.
set -u
cd "$(dirname "$0")"

RB=../ropebwt3
DIR=../docs/examples
TMP=tmp
# valgrind: ignore LLVM libomp runtime state (clang builds); see valgrind-libomp.supp
export VALGRIND_OPTS="${VALGRIND_OPTS:+$VALGRIND_OPTS }--suppressions=$(pwd)/valgrind-libomp.supp"
IDX="$TMP/pangenome.fmd"

n_pass=0
n_fail=0

fail() { n_fail=$((n_fail+1)); echo "FAIL: $1" >&2; }
pass() { n_pass=$((n_pass+1)); }

check_eq() { # check_eq <desc> <actual> <expected>
	if [ "$2" = "$3" ]; then pass; else fail "$1: got '$2' want '$3'"; fi
}

check_line_in() { # check_line_in <desc> <file> <exact line>
	if grep -qxF -- "$3" "$2" 2>/dev/null; then pass; else fail "$1: no line '$3' in $2"; fi
}

if [ ! -x "$RB" ]; then
	echo "FAIL: $RB not built; run 'make' first" >&2
	exit 1
fi

rm -rf "$TMP"
mkdir -p "$TMP"

# --- build the tiny pangenome index (same steps as docs/examples/run.sh) ---
"$RB" build -d -o "$IDX" "$DIR/pangenome.fa" >/dev/null 2>"$TMP/build.log" || { echo "FAIL: build failed"; cat "$TMP/build.log" >&2; exit 1; }
"$RB" ssa -s8 -o "$IDX.ssa" "$IDX" >/dev/null 2>"$TMP/ssa.log" || { echo "FAIL: ssa failed"; cat "$TMP/ssa.log" >&2; exit 1; }
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}
     END{if(n)print n"\t"l}' "$DIR/pangenome.fa" | gzip > "$IDX.len.gz"

# --- 1. baseline TSV output is unchanged by the new code ---
# These sections exercise the DEPRECATED flank-walking path and are pinned to golden output
# captured from it, so they pass --walk explicitly (refmap now requires --lift or --walk rather
# than silently defaulting to walking). Section 6 covers the supported --lift path; the two do
# not agree on insertion placement, which is documented there.
"$RB" refmap --ref-prefix=B73 --walk -t1 "$IDX" "$DIR/queries.fa" > "$TMP/baseline.tsv" 2>"$TMP/baseline.log"
check_eq "refmap exits 0 (baseline)" "$?" "0"
# carriers in index order (hits sorted by sequence, then position); --original-hit-order gives develop's
# sampling-dependent order (Oh43,B97,CML247,Mo17,Ki3,Tx303; checked in section 19)
check_line_in "baseline: ins_query PLACED, 6 carriers" "$TMP/baseline.tsv" \
	"$(printf 'ins_query\t150\tPLACED\t6\tMo17_chr1:+,CML247_chr1:+,Ki3_chr1:+,Oh43_chr1:+,Tx303_chr1:+,B97_chr1:+\tB73_chr1\t+\t300\t300\t0\t500')"
check_line_in "baseline: ref_query EXACT" "$TMP/baseline.tsv" \
	"$(printf 'ref_query\t150\tEXACT\t0\t.\tB73_chr1\t+\t250\t400\t150\t0')"
check_line_in "baseline: unrelated UNPLACED" "$TMP/baseline.tsv" \
	"$(printf 'unrelated\t120\tUNPLACED\t0\t.\t.\t.\t.\t.\t.\t.')"

# --- 2. --ps4g / --npy, no labels ---
"$RB" refmap --ref-prefix=B73 --walk --ps4g "$TMP/out.ps4g" --npy "$TMP/out.npy" -t1 "$IDX" "$DIR/queries.fa" \
	> "$TMP/out.tsv" 2>"$TMP/out.log"
rc=$?
check_eq "refmap exits 0 (--ps4g --npy)" "$rc" "0"

check_line_in "ps4g: header line 1" "$TMP/out.ps4g" "#PS4G"
check_line_in "ps4g: header line 2" "$TMP/out.ps4g" "#version=2.0"
check_line_in "ps4g: gamete table header" "$TMP/out.ps4g" "$(printf '#gamete\tgameteIndex\tcount')"
check_line_in "ps4g: gametes sorted, B73 first (0)" "$TMP/out.ps4g" "$(printf '#B73\t0\t1')"
check_line_in "ps4g: 6 non-reference carriers, alphabetical from index 1" "$TMP/out.ps4g" "$(printf '#B97\t1\t3')"
check_line_in "ps4g: data section header" "$TMP/out.ps4g" "$(printf 'gameteSet\trefContig\trefPosBinned\tcount')"
check_line_in "ps4g: ref_query's EXACT hit contributes gamete B73 only (not equivalent to any carrier)" "$TMP/out.ps4g" \
	"$(printf '0\tchr1\t0\t1')"
check_line_in "ps4g: the 3 PLACED reads at the insertion share one 6-carrier gameteSet, count aggregated to 3" "$TMP/out.ps4g" \
	"$(printf '1,2,3,4,5,6\tchr1\t1\t3')"
# refContig must be the bare contig name ("chr1"), never a stray leading '_' left
# over from a --ref-prefix that (like the real-world --ref-prefix=B73 used here
# and in the project's own scripts) doesn't itself include the separator.
check_eq "ps4g: no data row's refContig has a stray leading underscore" \
	"$(awk 'BEGIN{FS="\t"} /^gameteSet/{p=1;next} p && $2 ~ /^_/{print $2}' "$TMP/out.ps4g")" ""

# invariant: #TotalUniqueCounts must equal the sum of the data rows' count column
declare_total=$(grep '^#TotalUniqueCounts:' "$TMP/out.ps4g" | awk '{print $2}')
row_total=$(awk 'BEGIN{FS="\t"} /^gameteSet/{p=1;next} p{s+=$4} END{print s+0}' "$TMP/out.ps4g")
check_eq "ps4g: #TotalUniqueCounts equals sum of data-row counts" "$declare_total" "$row_total"

# invariant: no PS4G row lists a gamete index that isn't in the gamete table.
# (Deliberately pure awk, not grep -c with a \t pattern: plain POSIX/GNU grep
# does not expand \t to a tab in its default BRE mode, unlike awk's ERE.)
bad_idx=$(awk 'BEGIN{FS="\t"; n=0}
	/^#PS4G$/{next} /^#version=/{next} /^#Command:/{next} /^#TotalUniqueCounts:/{next}
	/^#gamete\tgameteIndex\tcount$/{next}
	/^#/{n++; next}
	/^gameteSet/{p=1; next}
	p{ split($1,a,","); for (i in a) if (a[i]+0 >= n) print "bad:"a[i] }
' "$TMP/out.ps4g")
check_eq "ps4g: every gameteSet index is within the gamete table" "$bad_idx" ""

# --- npy: shape/dtype readable without a numpy dependency (ASCII header is self-describing) ---
npy_header=$(head -c 200 "$TMP/out.npy" | tr -d '\0')
case "$npy_header" in
	*'<i4'*) pass ;;
	*) fail "npy: header does not declare dtype <i4: $npy_header" ;;
esac
shape=$(echo "$npy_header" | grep -oE "'shape': \([0-9]+, [0-9]+\)" | grep -oE '[0-9]+' | tr '\n' ' ')
check_eq "npy: shape is 2 bins x 9 columns (7 gametes + 2 labels)" "$shape" "2 9 "

check_line_in "npy: gametes.tsv lists all 7 samples, B73 first" "$TMP/out.npy.gametes.tsv" "$(printf '0\tB73')"
check_line_in "npy: bins.tsv row for the insertion locus (bin 1, contig stripped)" "$TMP/out.npy.bins.tsv" "$(printf '1\tchr1\t1')"

# --- 2b. --npy-binary: same locations, but presence (1) instead of the read count ---
"$RB" refmap --ref-prefix=B73 --walk --npy "$TMP/binary.npy" --npy-binary -t1 "$IDX" "$DIR/queries.fa" \
	> /dev/null 2>"$TMP/binary.log"
check_eq "refmap exits 0 (--npy-binary)" "$?" "0"
hdr_len_bin=$(python3 - "$TMP/binary.npy" <<'EOF' 2>/dev/null
import sys
with open(sys.argv[1], 'rb') as f:
    f.read(8)
    hlen = int.from_bytes(f.read(2), 'little')
    print(10 + hlen)
EOF
)
if [ -n "$hdr_len_bin" ]; then
	# row1 = the insertion-locus row (6-carrier gameteSet); B97 is gamete column 1
	cnt_mode=$(od -An -tu4 -j $(( hdr_len_bin + (1*9+1)*4 )) -N4 "$TMP/out.npy" | tr -d ' ')
	bin_mode=$(od -An -tu4 -j $(( hdr_len_bin + (1*9+1)*4 )) -N4 "$TMP/binary.npy" | tr -d ' ')
	check_eq "npy: default mode keeps the read count (3 reads placed there)" "$cnt_mode" "3"
	check_eq "npy: --npy-binary clips the same cell to presence (1)" "$bin_mode" "1"
else
	echo "SKIP: --npy-binary cell check needs python3 to locate the .npy data offset" >&2
fi

# --- 3. --label-bed: diploid training labels ---
# chrom is the bare contig name ("chr1", not "_chr1"): this exercises
# bed_resolve_contig's contig_suffix-based match against --ref-prefix=B73
# (no trailing underscore), the same convention the project's own scripts use.
cat > "$TMP/labels.bed" <<'EOF'
chr1	0	100	B73
chr1	200	400	Ki3	Mo17
EOF
"$RB" refmap --ref-prefix=B73 --walk --npy "$TMP/labeled.npy" --label-bed "$TMP/labels.bed" -t1 "$IDX" "$DIR/queries.fa" \
	> /dev/null 2>"$TMP/labeled.log"
check_eq "refmap exits 0 (--label-bed)" "$?" "0"

read_col() { # read_col <npy> <row> <col> <ncols>  (best-effort raw int32 read via od)
	od -An -tu4 -j $(( 128 + ($2 * $4 + $3) * 4 )) -N4 "$1" | tr -d ' '
}
# both rows have 9 columns (7 gametes + 2 labels); label cols are index 7,8.
# NOTE: npy data starts after a header whose length varies with shape-string
# width, so we locate it by searching for the newline that ends the ASCII
# header instead of assuming a fixed offset.
hdr_len=$(python3 - "$TMP/labeled.npy" <<'EOF' 2>/dev/null
import sys
with open(sys.argv[1], 'rb') as f:
    f.read(8)
    hlen = int.from_bytes(f.read(2), 'little')
    print(10 + hlen)
EOF
)
if [ -n "$hdr_len" ]; then
	g0=$(od -An -tu4 -j $(( hdr_len + (0*9+7)*4 )) -N4 "$TMP/labeled.npy" | tr -d ' ')
	g1=$(od -An -tu4 -j $(( hdr_len + (0*9+8)*4 )) -N4 "$TMP/labeled.npy" | tr -d ' ')
	k0=$(od -An -tu4 -j $(( hdr_len + (1*9+7)*4 )) -N4 "$TMP/labeled.npy" | tr -d ' ')
	k1=$(od -An -tu4 -j $(( hdr_len + (1*9+8)*4 )) -N4 "$TMP/labeled.npy" | tr -d ' ')
	check_eq "npy: bin0 label columns are homozygous B73 (0,0) from the single-sample BED row" "$g0 $g1" "0 0"
	check_eq "npy: bin1 label columns are diploid Ki3/Mo17 (3,4) from the two-sample BED row" "$k0 $k1" "3 4"
else
	echo "SKIP: label column check needs python3 to locate the .npy data offset" >&2
fi

# --- optional deeper check: load with numpy if any interpreter on this box has it ---
NPY_PY=""
for cand in python3 /home/zrm22/mambaforge/envs/ml-impute-env/bin/python /home/zrm22/mambaforge/envs/phg-ml/bin/python; do
	if command -v "$cand" >/dev/null 2>&1 && "$cand" -c "import numpy" >/dev/null 2>&1; then NPY_PY="$cand"; break; fi
done
if [ -n "$NPY_PY" ]; then
	"$NPY_PY" - "$TMP/out.npy" "$TMP/labeled.npy" <<'EOF'
import sys, numpy as np
a = np.load(sys.argv[1])
assert a.shape == (2, 9) and a.dtype == np.int32, f"unexpected out.npy shape/dtype: {a.shape} {a.dtype}"
assert (a[:, -2:] == -1).all(), "out.npy (no --label-bed) should have all-(-1,-1) label columns"
assert a[0].tolist() == [1,0,0,0,0,0,0,-1,-1], f"unexpected out.npy row0: {a[0].tolist()}"
assert a[1].tolist() == [0,3,3,3,3,3,3,-1,-1], f"unexpected out.npy row1: {a[1].tolist()}"
b = np.load(sys.argv[2])
assert b[0,-2:].tolist() == [0,0] and b[1,-2:].tolist() == [3,4], f"unexpected labeled.npy labels: {b[:,-2:].tolist()}"
print("PYNPY_OK")
EOF
	if [ $? -eq 0 ]; then pass; else fail "numpy deep-check ($NPY_PY) raised an assertion"; fi
else
	echo "SKIP: no python3 with numpy found on PATH; skipping the numpy load/shape/value deep-check" >&2
fi

# --- generic PS4G<->npy correspondence check (verify_ps4g_npy.py), same numpy interpreter ---
if [ -n "$NPY_PY" ]; then
	if "$NPY_PY" verify_ps4g_npy.py "$TMP/out.ps4g" "$TMP/out.npy" > "$TMP/verify.log" 2>&1; then
		pass
	else
		fail "verify_ps4g_npy.py found a mismatch between out.ps4g and out.npy"
		cat "$TMP/verify.log" >&2
	fi
else
	echo "SKIP: verify_ps4g_npy.py needs a python3 with numpy" >&2
fi

# --- 4. --target-hits: stop once N PLACED/EXACT records are written ---
# NOTE on exact counts below: the outer read/process/write pipeline
# (kt_pipeline) always runs with 2 scheduling workers regardless of -t (-t only
# controls the per-batch compute parallelism inside each step), and its
# worker-ordering rule guarantees round N+1's read can start as soon as round
# N leaves its read step -- i.e. before round N's write has updated the hit
# counter. With -K set small enough to force ~1 record per round, this makes
# the overshoot an exact, deterministic "+1 record" every time (verified by
# running the same case 5x and getting an identical count each time), not a
# vague "a few more". `-t1` doesn't remove this overshoot (it's not about
# compute threading) but is used below anyway for a clean, singlethreaded run.

# 4a. PLACED counts toward the target too, not just EXACT (existing fixture:
# ins_query=PLACED, ins_query_rc=PLACED, ref_query=EXACT, in that file order).
"$RB" refmap --ref-prefix=B73 --walk --target-hits=2 -K 1 -t1 "$IDX" "$DIR/queries.fa" \
	> "$TMP/target2.tsv" 2>"$TMP/target2.log"
check_eq "refmap exits 0 (--target-hits=2)" "$?" "0"
t2_n=$(wc -l < "$TMP/target2.tsv" | tr -d ' ')
check_eq "target-hits=2: stops promptly (2..4 rows, pipeline overshoot bounded)" \
	"$([ "$t2_n" -ge 2 ] && [ "$t2_n" -le 4 ] && echo ok || echo "got=$t2_n")" "ok"
check_eq "target-hits=2: first 2 rows are ins_query,ins_query_rc" \
	"$(head -n 2 "$TMP/target2.tsv" | cut -f1 | tr '\n' ',')" "ins_query,ins_query_rc,"

# 4b. Tight, hand-computed fixture: 30 records alternating a known-EXACT 60bp
# chunk (e1..e15, lifted from pangenome.fa's B73_chr1) and the known-UNPLACED
# junk sequence already used as queries.fa's "unrelated" read (u1..u15).
EXACT_SEQ=$(awk 'NR==2' "$DIR/pangenome.fa")
JUNK_SEQ=$(awk '/^>unrelated/{getline; print}' "$DIR/queries.fa")
: > "$TMP/target_hits.fa"
for i in $(seq 1 15); do
	printf '>e%d\n%s\n' "$i" "$EXACT_SEQ" >> "$TMP/target_hits.fa"
	printf '>u%d\n%s\n' "$i" "$JUNK_SEQ" >> "$TMP/target_hits.fa"
done

"$RB" refmap --ref-prefix=B73 --walk --target-hits=5 -K 10 -t1 "$IDX" "$TMP/target_hits.fa" \
	> "$TMP/target5.tsv" 2>"$TMP/target5.log"
check_eq "refmap exits 0 (--target-hits=5, new fixture)" "$?" "0"
t5_n=$(wc -l < "$TMP/target5.tsv" | tr -d ' ')
t5_ex=$(awk -F'\t' '$1 ~ /^e/{c++} END{print c+0}' "$TMP/target5.tsv")
check_eq "target-hits=5: stops promptly (9..12 rows, pipeline overshoot bounded)" \
	"$([ "$t5_n" -ge 9 ] && [ "$t5_n" -le 12 ] && echo ok || echo "got=$t5_n")" "ok"
check_eq "target-hits=5: at least 5 EXACT rows collected" \
	"$([ "$t5_ex" -ge 5 ] && echo ok || echo "got=$t5_ex")" "ok"
check_eq "target-hits=5: all e* rows are actually status EXACT" \
	"$(awk -F'\t' '$1 ~ /^e/{print $3}' "$TMP/target5.tsv" | sort -u | tr '\n' ',')" "EXACT,"
check_eq "target-hits=5: all u* junk rows are actually status UNPLACED (not filtered out)" \
	"$(awk -F'\t' '$1 ~ /^u/{print $3}' "$TMP/target5.tsv" | sort -u | tr '\n' ',')" "UNPLACED,"

# 4c. Shortfall: requesting more PLACED/EXACT than exist must not error, must
# still process the whole input, and must warn with the actual count found.
"$RB" refmap --ref-prefix=B73 --walk --target-hits=100 -K 10 -t1 "$IDX" "$TMP/target_hits.fa" \
	> "$TMP/target100.tsv" 2>"$TMP/target100.log"
check_eq "refmap exits 0 even when the target is never reached (not an error)" "$?" "0"
check_eq "target-hits=100 (unreachable, only 15 EXACT exist): all 30 input records still processed" \
	"$(wc -l < "$TMP/target100.tsv" | tr -d ' ')" "30"
check_line_in "target-hits=100: WARNING reports the requested target and the actual count found" "$TMP/target100.log" \
	"WARNING: --target-hits=100 requested but the input was exhausted after only 15 PLACED/EXACT records"

# --- 5. the lift path, chaining, and PAV breakpoint anchoring ---
# --lift is the supported resolution path (walking is deprecated); `chain` unites a read's SMEMs
# for RNAseq; and `chain --lift` adds the PAV fallback for reads with no reference-hitting SMEM.
# The fixture is ideal for this: ins_query is 150 bp from the middle of a 500 bp insertion that
# every non-B73 assembly carries and the reference lacks.
LIFT="$TMP/pangenome.lift"
# -k/-s must be far below the defaults (100/2000): the whole fixture reference is 600 bp.
"$RB" lift --ref-prefix=B73 -k 31 -s 50 -o "$LIFT" "$IDX" "$DIR/pangenome.fa" \
	>/dev/null 2>"$TMP/lift.log"
check_eq "lift builds on the fixture" "$?" "0"
check_eq "lift file is non-empty" "$([ -s "$LIFT" ] && echo yes || echo no)" "yes"

# refmap must now be told which resolution path to use rather than silently walking.
"$RB" refmap --ref-prefix=B73 -t1 "$IDX" "$DIR/queries.fa" >/dev/null 2>"$TMP/nopath.log"
check_eq "refmap without --lift/--walk exits non-zero" "$([ $? -ne 0 ] && echo yes || echo no)" "yes"
if grep -q -- "--lift=FILE" "$TMP/nopath.log"; then pass; else fail "refmap error names --lift as the standard path"; fi

# refmap --lift agrees with the walk golden on STATUS and CARRIERS.
"$RB" refmap --ref-prefix=B73 --lift="$LIFT" -t1 "$IDX" "$DIR/queries.fa" \
	> "$TMP/lift.tsv" 2>"$TMP/liftrun.log"
check_eq "refmap --lift exits 0" "$?" "0"
check_eq "refmap --lift: ins_query PLACED with 6 carriers" \
	"$(awk -F'\t' '$1=="ins_query"{print $3"/"$4}' "$TMP/lift.tsv")" "PLACED/6"
check_line_in "refmap --lift: ref_query EXACT, unchanged from walk" "$TMP/lift.tsv" \
	"$(printf 'ref_query\t150\tEXACT\t0\t.\tB73_chr1\t+\t250\t400\t150\t0')"
check_eq "refmap --lift: unrelated still UNPLACED" \
	"$(awk -F'\t' '$1=="unrelated"{print $3}' "$TMP/lift.tsv")" "UNPLACED"
# NOTE: walk and lift do NOT agree on where insertion content lands. Walk reports the insertion
# point and size (300 / ins_size 500); lift reports a projected colinear coordinate with no size,
# because --lift-mad defaults to 200 kb and nothing in a 1.1 kb fixture exceeds it. Recorded, not
# asserted as equal -- `chain --lift` below is the path that resolves insertions properly.

# `chain` alone is reference-anchored: a read living entirely in the insertion has no reference
# SMEM and is dropped. Only the read that spans reference sequence survives.
"$RB" chain --ref-prefix=B73 -t1 "$IDX" "$DIR/queries.fa" > "$TMP/chain.tsv" 2>"$TMP/chain.log"
check_eq "chain exits 0" "$?" "0"
check_line_in "chain: ref_query placed at the exact reference base, B73 only" "$TMP/chain.tsv" \
	"$(printf 'ref_query\tchr1\t250\t0')"
check_eq "chain without --lift emits no pav: rows" \
	"$(grep -c 'pav:' "$TMP/chain.tsv")" "0"
check_eq "chain without --lift drops the insertion reads" \
	"$(grep -cE '^ins_query' "$TMP/chain.tsv")" "0"

# `chain --lift` rescues them via PAV breakpoint anchoring. --pav-grid=0 disables the 5 kb
# presence/absence grid, which is wider than this entire 600 bp fixture contig.
"$RB" chain --ref-prefix=B73 --lift="$LIFT" --pav-grid=0 -t1 "$IDX" "$DIR/queries.fa" \
	> "$TMP/pav.tsv" 2>"$TMP/pav.log"
check_eq "chain --lift exits 0" "$?" "0"
# class column: 1 = INSERTION (absent from the reference, placed at the nearest breakpoint),
# 0 = DIVERGED (present in the reference but too divergent to share a SMEM).
check_line_in "chain --lift: ins_query -> pav row, all 6 non-reference assemblies, class insertion" \
	"$TMP/pav.tsv" "$(printf 'ins_query\tpav:chr1\t250\t1,2,3,4,5,6\t1')"
check_line_in "chain --lift: reverse complement placed identically" \
	"$TMP/pav.tsv" "$(printf 'ins_query_rc\tpav:chr1\t250\t1,2,3,4,5,6\t1')"
check_line_in "chain --lift: one SNP inside the insertion still places" \
	"$TMP/pav.tsv" "$(printf 'ins_query_1snp\tpav:chr1\t250\t1,2,3,4,5,6\t1')"
check_line_in "chain --lift: ref_query is an ordinary row, not pav:" "$TMP/pav.tsv" \
	"$(printf 'ref_query\tchr1\t250\t0')"
check_eq "chain --lift: pav rows never contain the reference assembly (index 0)" \
	"$(awk -F'\t' '$2 ~ /^pav:/ {n=split($4,g,","); for(i=1;i<=n;i++) if(g[i]=="0") bad++} END{print bad+0}' "$TMP/pav.tsv")" "0"
check_eq "chain --lift: unrelated read produces no row" \
	"$(grep -c '^unrelated' "$TMP/pav.tsv")" "0"

# the specificity floor: no assembly-only match reaches 200 bp in 150 bp reads, so all pav rows go
"$RB" chain --ref-prefix=B73 --lift="$LIFT" --pav-grid=0 --pav-min-len=200 -t1 "$IDX" "$DIR/queries.fa" \
	> "$TMP/pavmin.tsv" 2>/dev/null
check_eq "--pav-min-len above the read length suppresses every pav row" \
	"$(grep -c 'pav:' "$TMP/pavmin.tsv")" "0"
check_line_in "--pav-min-len does not affect reference-anchored rows" "$TMP/pavmin.tsv" \
	"$(printf 'ref_query\tchr1\t250\t0')"

# the 5 kb default grid snaps the breakpoint; on this fixture that collapses it to 0
"$RB" chain --ref-prefix=B73 --lift="$LIFT" -t1 "$IDX" "$DIR/queries.fa" > "$TMP/pavgrid.tsv" 2>/dev/null
check_eq "default --pav-grid snaps the breakpoint (250 -> 0 at 5 kb)" \
	"$(awk -F'\t' '$1=="ins_query"{print $3}' "$TMP/pavgrid.tsv")" "0"

# --diverged-rows policy switch is accepted; this fixture yields only insertions, so dropping
# diverged rows must not change the output
"$RB" chain --ref-prefix=B73 --lift="$LIFT" --pav-grid=0 --diverged-rows=drop -t1 "$IDX" \
	"$DIR/queries.fa" > "$TMP/pavdrop.tsv" 2>/dev/null
check_eq "--diverged-rows=drop accepted" "$?" "0"
check_eq "--diverged-rows=drop leaves the all-insertion output unchanged" \
	"$(cmp -s "$TMP/pav.tsv" "$TMP/pavdrop.tsv" && echo same || echo differ)" "same"
"$RB" chain --ref-prefix=B73 --lift="$LIFT" --diverged-rows=bogus -t1 "$IDX" "$DIR/queries.fa" \
	>/dev/null 2>"$TMP/badarg.log"
check_eq "--diverged-rows rejects an invalid value" "$([ $? -ne 0 ] && echo yes || echo no)" "yes"

# --- 6. chain --anchor-dist-npy: the same ternary + distance block refmap writes ---
# chain feeds the same PS4G/npy accumulator as refmap, so --anchor-dist-npy must give the same
# (3*n_gamete+2)-column layout and sidecars. A synthetic spliced read (B73[0,60) + B73[400,460),
# a 340 bp "intron") checks that each exon segment becomes its own row at its own start bin,
# carrying the read's chain-wide founder set.
B73_SEQ=$(awk '/^>B73_chr1/{f=1;next}/^>/{f=0}f' "$DIR/pangenome.fa" | tr -d '\n')
{ cat "$DIR/queries.fa"; printf '>spliced_query\n%s%s\n' "${B73_SEQ:0:60}" "${B73_SEQ:400:60}"; } > "$TMP/chain_q.fa"

"$RB" chain --ref-prefix=B73 --npy "$TMP/cad_nolift.npy" --anchor-dist-npy -t1 "$IDX" "$TMP/chain_q.fa" \
	>/dev/null 2>"$TMP/cad_nolift.log"
check_eq "chain --anchor-dist-npy without --lift exits non-zero" "$([ $? -ne 0 ] && echo yes || echo no)" "yes"
check_line_in "chain --anchor-dist-npy without --lift names the missing option (same error as refmap)" \
	"$TMP/cad_nolift.log" "ERROR: --anchor-dist-npy requires --lift=FILE"

"$RB" chain --ref-prefix=B73 --lift="$LIFT" --pav-grid=0 --ps4g "$TMP/cad_plain.ps4g" --npy "$TMP/cad_plain.npy" \
	-t1 "$IDX" "$TMP/chain_q.fa" > "$TMP/cad_plain.tsv" 2>/dev/null
check_eq "chain --npy (plain) exits 0" "$?" "0"
"$RB" chain --ref-prefix=B73 --lift="$LIFT" --pav-grid=0 --ps4g "$TMP/cad.ps4g" --npy "$TMP/cad.npy" \
	--anchor-dist-npy --anchor-dist-thresh=2000 -t1 "$IDX" "$TMP/chain_q.fa" > "$TMP/cad.tsv" 2>/dev/null
check_eq "chain --anchor-dist-npy exits 0" "$?" "0"
check_eq "chain --anchor-dist-npy leaves stdout unchanged" \
	"$(cmp -s "$TMP/cad_plain.tsv" "$TMP/cad.tsv" && echo same || echo differ)" "same"
check_eq "chain --anchor-dist-npy leaves the PS4G file unchanged (modulo #Command)" \
	"$(cmp -s <(grep -v '^#Command' "$TMP/cad_plain.ps4g") <(grep -v '^#Command' "$TMP/cad.ps4g") && echo same || echo differ)" "same"
check_eq "chain --anchor-dist-npy leaves bins.tsv unchanged" \
	"$(cmp -s "$TMP/cad_plain.npy.bins.tsv" "$TMP/cad.npy.bins.tsv" && echo same || echo differ)" "same"
check_line_in "chain spliced read: exon 1 row at its own start" "$TMP/cad.tsv" "$(printf 'spliced_query\tchr1\t0\t0,1,2,3,4,5,6')"
check_line_in "chain spliced read: exon 2 row at its own start" "$TMP/cad.tsv" "$(printf 'spliced_query\tchr1\t400\t0,1,2,3,4,5,6')"
cad_header=$(head -c 200 "$TMP/cad.npy" | tr -d '\0')
cad_shape=$(echo "$cad_header" | grep -oE "'shape': \([0-9]+, [0-9]+\)" | grep -oE '[0-9]+' | tr '\n' ' ')
check_eq "chain --anchor-dist-npy: 4 rows x 23 columns (3*7 gametes + 2 labels)" "$cad_shape" "4 23 "
check_line_in "chain --anchor-dist-npy writes the layout sidecar (ternary block)" "$TMP/cad.npy.layout.tsv" \
	"$(printf 'ternary\t7\t14\tmatch(1)/diverged(0)/deletion(-1) per founder')"
check_eq "plain chain --npy writes no layout sidecar" "$([ -e "$TMP/cad_plain.npy.layout.tsv" ] && echo yes || echo no)" "no"

"$RB" refmap --ref-prefix=B73 --lift="$LIFT" --npy "$TMP/rad.npy" --anchor-dist-npy -t1 "$IDX" "$TMP/chain_q.fa" \
	>/dev/null 2>/dev/null
check_eq "refmap --anchor-dist-npy exits 0 on the same input" "$?" "0"
check_eq "chain and refmap write the same layout sidecar" \
	"$(cmp -s "$TMP/rad.npy.layout.tsv" "$TMP/cad.npy.layout.tsv" && echo same || echo differ)" "same"

if [ -n "$NPY_PY" ]; then
	"$NPY_PY" - "$TMP/cad_plain.npy" "$TMP/cad.npy" "$TMP/rad.npy" <<'EOF'
import sys, numpy as np
plain, wide, rwide = (np.load(f) for f in sys.argv[1:4])
K = 7
assert wide.dtype == np.int32 and wide.shape == (4, 3 * K + 2), wide.shape
assert rwide.dtype == wide.dtype and rwide.shape[1] == wide.shape[1], (rwide.shape, wide.shape)
# the count block and the label columns are exactly the plain --npy output
assert (wide[:, :K] == plain[:, :K]).all() and (wide[:, -2:] == plain[:, -2:]).all()
for a in (wide, rwide):  # refmap's definition, applied cell by cell, holds for both commands
    cnt, tern, dist = a[:, :K], a[:, K:2*K], a[:, 2*K:3*K]
    assert set(np.unique(tern)) <= {-1, 0, 1}
    assert ((tern == 1) == (cnt > 0)).all(), "ternary match must be exactly the row's founder set"
    off = tern != 1
    assert ((tern == 0) == (off & (dist >= 0) & (dist <= 2000))).all()
    assert ((tern == -1) == (off & ((dist < 0) | (dist > 2000)))).all()
    assert (dist[:, 0] == 0).all(), "reference gamete distance is 0 by construction"
# rows: bin0 {B73} (ref_query), bin0 {1..6} (insertion reads), bin0 {all} and bin1 {all} (spliced read)
assert wide[:, K:2*K].tolist() == [[1,0,0,0,0,0,0], [0,1,1,1,1,1,1], [1]*7, [1]*7], wide[:, K:2*K].tolist()
assert wide[2, :K].tolist() == [1]*7 and wide[3, :K].tolist() == [1]*7, "one count per exon segment"
print("CHAIN_ANCHOR_DIST_OK")
EOF
	if [ $? -eq 0 ]; then pass; else fail "chain --anchor-dist-npy numpy check raised an assertion"; fi
else
	echo "SKIP: chain --anchor-dist-npy numpy check needs a python3 with numpy" >&2
fi

# --- 7. chain never links SMEMs on different reference contigs ---
# Two unrelated reference contigs: B73_chr1 (copied into Oh43) and B73_chr2 (copied into Mo17). The
# read is 80 bp of chr1 at 1000 followed by 80 bp of chr2 at 1020, so the two SMEMs sit at
# similar coordinates on different contigs. Linking them would emit one chr1 row whose founder set is
# {B73,Oh43} ∩ {B73,Mo17} = {B73}; the colinear DP must instead keep them apart, leaving the best
# single-contig chain. With this seed the chr2 SMEM extends 2 bp left into the chr1 half (the random
# sequences share those bases), so it is the longer one and wins: chr2 at 1018, B73 + Mo17 = 0,1.
awk 'BEGIN{srand(7); split("ACGT", b, ""); for (c = 1; c <= 2; ++c) { s = ""; for (i = 0; i < 3000; ++i) s = s b[int(rand()*4)+1]; seq[c] = s }
     print ">B73_chr1"; print seq[1]; print ">B73_chr2"; print seq[2]; print ">Oh43_chr1"; print seq[1]; print ">Mo17_chr2"; print seq[2]
     print substr(seq[1], 1001, 80) substr(seq[2], 1021, 80) > "'"$TMP"'/xcontig_query.seq"}' > "$TMP/xcontig.fa"
printf '>xcontig\n%s\n' "$(cat "$TMP/xcontig_query.seq")" > "$TMP/xcontig_query.fa"
"$RB" build -d -o "$TMP/xcontig.fmd" "$TMP/xcontig.fa" >/dev/null 2>"$TMP/xcontig_build.log" &&
	"$RB" ssa -s8 -o "$TMP/xcontig.fmd.ssa" "$TMP/xcontig.fmd" >/dev/null 2>>"$TMP/xcontig_build.log"
check_eq "cross-contig fixture builds" "$?" "0"
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}
     END{if(n)print n"\t"l}' "$TMP/xcontig.fa" | gzip > "$TMP/xcontig.fmd.len.gz"
"$RB" chain --ref-prefix=B73 -t1 "$TMP/xcontig.fmd" "$TMP/xcontig_query.fa" > "$TMP/xcontig.tsv" 2>"$TMP/xcontig.log"
check_eq "chain exits 0 (cross-contig read)" "$?" "0"
check_eq "chain: one row for the cross-contig read" "$(grep -c '^xcontig' "$TMP/xcontig.tsv")" "1"
check_line_in "chain: SMEMs on different contigs are not chained (best single-contig chain, B73 + Mo17)" \
	"$TMP/xcontig.tsv" "$(printf 'xcontig\tchr2\t1018\t0,1')"
check_eq "chain: no row with the cross-contig intersection {B73} alone" \
	"$(awk -F'\t' '$1=="xcontig" && $4=="0"' "$TMP/xcontig.tsv" | wc -l | tr -d ' ')" "0"

# --- 8. chain --support=best: founder set = the assemblies that best explain the read ---
# B73_chr1 and Mo17_chr1 are identical random sequence; Zd_chr1 is the same with SNPs at 1130 and
# 1160 -- a diverged allele. The donor read is Zd's [1100,1250) with one extra base change at read
# offset 110 (the donor is a different accession than Zd), so it matches no assembly end to end:
# SMEMs [0,110) in Zd only and [111,150) in all three (B73's own match [61,110) is contained in the
# Zd SMEM, so it is not super-maximal). The default rule keeps only reference-hitting SMEMs, so the
# read is called {B73,Mo17,Zd}; --support=best counts the Zd-only SMEM (150 bases for Zd vs 39) and
# calls Zd alone, at the same placement. A B73-allele read
# from the same region stays {B73,Mo17}; a read outside the diverged region stays {all three}.
awk 'BEGIN{srand(11); split("ACGT", b, ""); s = ""; for (i = 0; i < 3000; ++i) s = s b[int(rand()*4)+1]
     z = s; for (p = 1130; p <= 1160; p += 30) { c = substr(z, p+1, 1); n = (c == "A")? "C" : "A"; z = substr(z, 1, p) n substr(z, p+2) }
     print ">B73_chr1"; print s; print ">Mo17_chr1"; print s; print ">Zd_chr1"; print z
     d = substr(z, 1101, 150); c = substr(d, 111, 1); n = (c == "G")? "T" : "G"; d = substr(d, 1, 110) n substr(d, 112)
     print ">donor_read\n" d > "'"$TMP"'/sup_q.fa"
     print ">b73_read\n" substr(s, 1101, 150) >> "'"$TMP"'/sup_q.fa"
     print ">shared_read\n" substr(s, 2001, 150) >> "'"$TMP"'/sup_q.fa"}' > "$TMP/sup.fa"
"$RB" build -d -o "$TMP/sup.fmd" "$TMP/sup.fa" >/dev/null 2>"$TMP/sup_build.log" &&
	"$RB" ssa -s8 -o "$TMP/sup.fmd.ssa" "$TMP/sup.fmd" >/dev/null 2>>"$TMP/sup_build.log"
check_eq "support fixture builds" "$?" "0"
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}
     END{if(n)print n"\t"l}' "$TMP/sup.fa" | gzip > "$TMP/sup.fmd.len.gz"
"$RB" lift --ref-prefix=B73 -k 31 -s 20 -o "$TMP/sup.lift" "$TMP/sup.fmd" "$TMP/sup.fa" >/dev/null 2>"$TMP/sup_lift.log"
check_eq "support fixture lift builds" "$?" "0"
SUPC="chain --ref-prefix=B73 -l 19 --lift=$TMP/sup.lift -t1"
"$RB" $SUPC "$TMP/sup.fmd" "$TMP/sup_q.fa" > "$TMP/sup_default.tsv" 2>"$TMP/sup_default.log"
check_eq "chain (default support) exits 0" "$?" "0"
"$RB" $SUPC --support=chain "$TMP/sup.fmd" "$TMP/sup_q.fa" > "$TMP/sup_chain.tsv" 2>/dev/null
check_eq "--support=chain is byte-identical to the default" "$(cmp -s "$TMP/sup_default.tsv" "$TMP/sup_chain.tsv" && echo same)" "same"
check_eq "default rule: the donor read's set includes B73 (the bias --support=best fixes)" \
	"$(awk -F'\t' '$1=="donor_read"{print $4}' "$TMP/sup_default.tsv")" "0,1,2"
"$RB" $SUPC --support=best "$TMP/sup.fmd" "$TMP/sup_q.fa" > "$TMP/sup_best.tsv" 2>"$TMP/sup_best.log"
check_eq "chain --support=best exits 0" "$?" "0"
check_eq "--support=best: donor read -> Zd alone (gamete 2), same placement as default" \
	"$(awk -F'\t' '$1=="donor_read"{print $2":"$3":"$4}' "$TMP/sup_best.tsv")" \
	"$(awk -F'\t' '$1=="donor_read"{print $2":"$3}' "$TMP/sup_default.tsv"):2"
check_eq "--support=best: B73-allele read -> B73 + Mo17" \
	"$(awk -F'\t' '$1=="b73_read"{print $4}' "$TMP/sup_best.tsv")" "0,1"
check_eq "--support=best: read in shared sequence -> all three" \
	"$(awk -F'\t' '$1=="shared_read"{print $4}' "$TMP/sup_best.tsv")" "0,1,2"
"$RB" $SUPC --support=best --support-tol=200 "$TMP/sup.fmd" "$TMP/sup_q.fa" > "$TMP/sup_tol.tsv" 2>/dev/null
check_eq "--support-tol larger than the read keeps every assembly with any support" \
	"$(awk -F'\t' '$1=="donor_read"{print $4}' "$TMP/sup_tol.tsv")" "0,1,2"
"$RB" $SUPC --support=bogus "$TMP/sup.fmd" "$TMP/sup_q.fa" >/dev/null 2>&1
check_eq "--support=bogus exits non-zero" "$([ $? -ne 0 ] && echo yes || echo no)" "yes"

# --- 9. chain output does not depend on the suffix-array sampling rate (hit order) ---
# rb3_ssa_multi returns an interval's occurrences in an order that depends on `ssa -s`; chain keeps
# the first reference hit and breaks ties by order, so the hits are sorted before use. Same index,
# SA sampled at 1/256 and 1/2: chain output (stdout, PS4G and npy) must be byte-identical.
cp "$TMP/pangenome.fmd" "$TMP/ss2.fmd"; cp "$IDX.len.gz" "$TMP/ss2.fmd.len.gz"
"$RB" ssa -s1 -o "$TMP/ss2.fmd.ssa" "$TMP/ss2.fmd" >/dev/null 2>"$TMP/ss2.log"
for ix in "$IDX" "$TMP/ss2.fmd"; do
	tag=$(basename "$ix" .fmd)
	"$RB" chain --ref-prefix=B73 -l 19 --lift="$LIFT" --support=best --ps4g "$TMP/ho_$tag.ps4g" --npy "$TMP/ho_$tag.npy" -t1 \
		"$ix" "$DIR/queries.fa" > "$TMP/ho_$tag.tsv" 2>/dev/null
done
check_eq "chain stdout identical across SA sampling rates" "$(cmp -s "$TMP/ho_pangenome.tsv" "$TMP/ho_ss2.tsv" && echo same)" "same"
check_eq "chain npy identical across SA sampling rates" "$(cmp -s "$TMP/ho_pangenome.npy" "$TMP/ho_ss2.npy" && echo same)" "same"
check_eq "chain PS4G identical across SA sampling rates (minus the command line)" \
	"$(diff <(grep -v '^#Command' "$TMP/ho_pangenome.ps4g") <(grep -v '^#Command' "$TMP/ho_ss2.ps4g") >/dev/null && echo same)" "same"

# --- 10. chain --dup-count: a collapsed duplicate read named <name>;x=N counts N times ---
# Every query three times (all reads) versus once each named ";x=3": identical PS4G and npy.
awk '/^>/{n=substr($1,2); next}{s[n]=s[n] $0; o[++k]=n} END{for (i=1;i<=k;++i) if (!(o[i] in d)) {d[o[i]]=1; for (r=0;r<3;++r) print ">" o[i] "_" r "\n" s[o[i]]; print ">" o[i] ";x=3\n" s[o[i]] > "'"$TMP"'/dup_collapsed.fa"}}' \
	"$DIR/queries.fa" > "$TMP/dup_full.fa"
"$RB" chain --ref-prefix=B73 -l 19 --lift="$LIFT" --insertion-rows=ordinary --ps4g "$TMP/dup_full.ps4g" --npy "$TMP/dup_full.npy" --anchor-dist-npy -t1 \
	"$IDX" "$TMP/dup_full.fa" > /dev/null 2>&1
"$RB" chain --ref-prefix=B73 -l 19 --lift="$LIFT" --insertion-rows=ordinary --dup-count --ps4g "$TMP/dup_coll.ps4g" --npy "$TMP/dup_coll.npy" --anchor-dist-npy -t1 \
	"$IDX" "$TMP/dup_collapsed.fa" > /dev/null 2>&1
check_eq "--dup-count: collapsed reads give the same npy as the duplicated input" \
	"$(cmp -s "$TMP/dup_full.npy" "$TMP/dup_coll.npy" && echo same)" "same"
check_eq "--dup-count: same PS4G counts (minus the command line)" \
	"$(diff <(grep -v '^#Command' "$TMP/dup_full.ps4g") <(grep -v '^#Command' "$TMP/dup_coll.ps4g") >/dev/null && echo same)" "same"
"$RB" chain --ref-prefix=B73 -l 19 --lift="$LIFT" --insertion-rows=ordinary --ps4g "$TMP/dup_nocount.ps4g" -t1 \
	"$IDX" "$TMP/dup_collapsed.fa" > /dev/null 2>&1
check_eq "without --dup-count the ;x=N suffix is ignored (counts differ from the duplicated input)" \
	"$(diff <(grep -v '^#Command' "$TMP/dup_full.ps4g") <(grep -v '^#Command' "$TMP/dup_nocount.ps4g") >/dev/null && echo same || echo differ)" "differ"

# --- 11. refmap --paired: mate pairs -> one PS4G/npy event per pair ---
# Fixture docs/examples/pe/ (generated by make_pe_fixture.py; see its docstring for the design):
# 4 genomes (gametes B73=0 Ki3=1 Mo17=2 Oh43=3), 40 clean pairs for the insert-size estimate and
# seven hand-built pairs P1..P7 covering CONC (with a founder-set intersection), SOLO, DISC, RESC,
# a reference-copy tie-break (P6) and --pe-trust-exact (P7).
PE="$DIR/pe"
PIDX="$TMP/pe.fmd"; PLIFT="$TMP/pe.lift"
"$RB" build -d -o "$PIDX" "$PE/pangenome.fa" >/dev/null 2>"$TMP/pe_build.log"
"$RB" ssa -s8 -o "$PIDX.ssa" "$PIDX" >/dev/null 2>>"$TMP/pe_build.log"
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n"\t"l}' "$PE/pangenome.fa" | gzip > "$PIDX.len.gz"
"$RB" lift --ref-prefix=B73 -k 31 -s 50 -o "$PLIFT" "$PIDX" "$PE/pangenome.fa" >/dev/null 2>>"$TMP/pe_build.log"
check_eq "paired fixture: index + lift build" "$?" "0"
PRM="refmap --ref-prefix=B73 --lift=$PLIFT -t2"

"$RB" $PRM --paired --ps4g="$TMP/pe.ps4g" --npy="$TMP/pe.npy" --ps4g-per-read="$TMP/pe.pr" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/pe.tsv" 2>"$TMP/pe.log"
check_eq "--paired (R1 R2) exits 0" "$?" "0"
check_eq "--paired: one row per mate (47 pairs)" "$(wc -l < "$TMP/pe.tsv" | tr -d ' ')" "94"
check_eq "--paired: every row gains exactly one trailing column (12)" \
	"$(awk -F'\t' '{print NF}' "$TMP/pe.tsv" | sort -u | tr '\n' ' ')" "12 "
pe_class() { awk -F'\t' -v n="$1" '$1==n{print $3"/"$NF}' "$TMP/pe.tsv"; }
check_eq "P1: projected mate + exact mate within the insert -> CONC" "$(pe_class P1/1) $(pe_class P1/2)" "PLACED/CONC EXACT/CONC"
check_eq "P2: two exact mates -> CONC" "$(pe_class P2/1) $(pe_class P2/2)" "EXACT/CONC EXACT/CONC"
check_eq "P3: one mate unplaceable -> SOLO" "$(pe_class P3/1) $(pe_class P3/2)" "EXACT/SOLO UNPLACED/SOLO"
check_eq "P4: exact mates 17 kb apart -> DISC" "$(pe_class P4/1) $(pe_class P4/2)" "EXACT/DISC EXACT/DISC"
check_eq "P5: projected mate rescued next to its exact mate -> MOVED/RESC" "$(pe_class P5/1) $(pe_class P5/2)" "PLACED/MOVED EXACT/RESC"
check_eq "P5: the moved mate's position is Mo17's projection (9200), not Ki3's TE copy (16100)" \
	"$(awk -F'\t' '$1=="P5/1"{print $8}' "$TMP/pe.tsv")" "9200"
check_eq "--paired: all 40 clean pairs CONC" "$(grep -c '^iso.*	CONC$' "$TMP/pe.tsv")" "80"
check_eq "P6: exact mate with two reference copies ends at the copy next to its mate (11000, not 19000)" \
	"$(awk -F'\t' '$1=="P6/1"{print $8}' "$TMP/pe.tsv")" "11000"
check_eq "P7: projected mate with nothing near its exact mate -> DISC by default" "$(pe_class P7/1) $(pe_class P7/2)" "PLACED/DISC EXACT/DISC"
# P6/1 has reference copies at 11000 and 19000; with sorted hits its first copy is 11000, next to its mate
# (insert 450 bp), so the pair is CONC at once and enters the estimate: (41 x 399.5 + 450) / 42 = 400.7.
# With --original-hit-order the first copy is 19000, P6 is rescued (RESC) and left out: 41 pairs, 399.5.
if grep -q 'insert size from 42 pairs: mean 400.7' "$TMP/pe.log"; then pass; else fail "--paired: insert size estimate (42 pairs, mean 400.7) not logged"; fi
check_eq "--paired: summary = 44 CONC+RESC (P6 lands in either), 1 SOLO, 2 DISC, 0 NONE" \
	"$(sed -n 's/.*] 47 pairs: \([0-9]*\) CONC, \([0-9]*\) RESC, \([0-9]*\) SOLO, \([0-9]*\) DISC, \([0-9]*\) NONE.*/\1+\2 \3 \4 \5/p' "$TMP/pe.log" | awk '{split($1,a,"+"); print a[1]+a[2], $2, $3, $4}')" "44 1 2 0"

# PS4G: one event per non-discordant pair, two per discordant one -> 40 + 5 + 2*2 = 49 counts
check_eq "--paired ps4g: #TotalUniqueCounts = 40 clean + P1,P2,P3,P5,P6 + 2 each for discordant P4, P7 = 49" \
	"$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/pe.ps4g")" "49"
check_eq "--paired ps4g: data-row counts sum to the total" \
	"$(awk -F'\t' 'f{s+=$4} /^gameteSet/{f=1} END{print s}' "$TMP/pe.ps4g")" "49"
check_line_in "P1 event: founders both mates share = {Mo17} only, at the exact mate (10300 -> bin 40)" "$TMP/pe.ps4g" "$(printf '2\tchr1\t40\t1')"
check_line_in "P5 event: default --pe-near-win (100 kb) keeps Ki3's copy 6.5 kb away with Mo17, bin 37" "$TMP/pe.ps4g" "$(printf '1,2\tchr1\t37\t1')"
check_line_in "per-read: P1 is one line named after the fragment" "$TMP/pe.pr" "$(printf 'P1\tchr1\t10300\t2')"
check_line_in "per-read: P3 (SOLO) uses the placed mate's set" "$TMP/pe.pr" "$(printf 'P3\tchr1\t14000\t0,1,2,3')"
check_eq "per-read: discordant P4 gives one line per mate" "$(grep -c '^P4/[12]	' "$TMP/pe.pr")" "2"
check_eq "per-read: 49 events (+ header)" "$(wc -l < "$TMP/pe.pr" | tr -d ' ')" "50"

# SOLO pair whose other mate is not placed: that mate's raw hits (still in its gamete list) are not
# evidence, so the event is the anchor's own set. FILTERED mate: --placed-min-proj=3 rejects the
# PLACED mates of P1/P5/P7 (2, 2 and 1 lift projections). UNPLACED mate: --lift-win=10 leaves
# them without a projection. Either way P1/P5/P7 turn SOLO, anchored at their EXACT mate 2.
"$RB" $PRM --paired --placed-min-proj=3 --ps4g-per-read="$TMP/pe_fm.pr" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/pe_fm.tsv" 2>/dev/null
check_eq "FILTERED mate: P1/P5/P7 become SOLO" "$(awk -F'\t' '$1=="P1/1"||$1=="P5/1"||$1=="P7/1"{printf "%s/%s ", $3, $NF}' "$TMP/pe_fm.tsv")" \
	"FILTERED/SOLO FILTERED/SOLO FILTERED/SOLO "
check_line_in "FILTERED mate: P1 (SOLO) event = the EXACT mate's set {B73,Mo17,Oh43}, not {Mo17}" "$TMP/pe_fm.pr" "$(printf 'P1\tchr1\t10300\t0,2,3')"
check_line_in "FILTERED mate: P5 (SOLO) event = all four, not the filtered TE mate's {Ki3,Mo17}" "$TMP/pe_fm.pr" "$(printf 'P5\tchr1\t9600\t0,1,2,3')"
check_line_in "FILTERED mate: P7 (SOLO) event = all four, not the filtered mate's {Ki3}" "$TMP/pe_fm.pr" "$(printf 'P7\tchr1\t6000\t0,1,2,3')"
"$RB" $PRM --paired --lift-win=10 --ps4g-per-read="$TMP/pe_um.pr" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/pe_um.tsv" 2>/dev/null
check_eq "UNPLACED mate: P1/P5/P7 become SOLO" "$(awk -F'\t' '$1=="P1/1"||$1=="P5/1"||$1=="P7/1"{printf "%s/%s ", $3, $NF}' "$TMP/pe_um.tsv")" \
	"UNPLACED/SOLO UNPLACED/SOLO UNPLACED/SOLO "
check_line_in "UNPLACED mate: P1 (SOLO) event = the EXACT mate's set" "$TMP/pe_um.pr" "$(printf 'P1\tchr1\t10300\t0,2,3')"
check_line_in "UNPLACED mate: P7 (SOLO) event = all four, not the unplaced mate's {Ki3}" "$TMP/pe_um.pr" "$(printf 'P7\tchr1\t6000\t0,1,2,3')"

# single-end run of the same reads, for contrast: P1 then gives two separate events
"$RB" $PRM --ps4g="$TMP/pe_se.ps4g" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/pe_se.tsv" 2>/dev/null
check_eq "without --paired: 11 columns, files read one after another" \
	"$(awk -F'\t' '{print NF}' "$TMP/pe_se.tsv" | sort -u | tr '\n' ' ')/$(wc -l < "$TMP/pe_se.tsv" | tr -d ' ')" "11 /94"
check_eq "without --paired: no P1 event has the Mo17-only set at bin 40" \
	"$(grep -c "^2	chr1	40	" "$TMP/pe_se.ps4g")" "0"
check_eq "without --paired: one event per placed read (93 = 94 reads minus P3's junk mate)" \
	"$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/pe_se.ps4g")/$(awk -F'\t' '$3=="PLACED"||$3=="EXACT"' "$TMP/pe_se.tsv" | wc -l | tr -d ' ')" "93/93"

# interleaved input == two files
"$RB" $PRM --paired --ps4g="$TMP/pe_il.ps4g" --npy="$TMP/pe_il.npy" "$PIDX" "$PE/interleaved.fa" > "$TMP/pe_il.tsv" 2>/dev/null
check_eq "--paired interleaved: same stdout as R1 R2" "$(cmp -s "$TMP/pe.tsv" "$TMP/pe_il.tsv" && echo same)" "same"
check_eq "--paired interleaved: same PS4G (minus the command line)" \
	"$(diff <(grep -v '^#Command' "$TMP/pe.ps4g") <(grep -v '^#Command' "$TMP/pe_il.ps4g") >/dev/null && echo same)" "same"
check_eq "--paired interleaved: same npy" "$(cmp -s "$TMP/pe.npy" "$TMP/pe_il.npy" && echo same)" "same"
# small batches (-K) must not split a pair; output identical
"$RB" $PRM --paired -K 250 "$PIDX" "$PE/interleaved.fa" > "$TMP/pe_k.tsv" 2>"$TMP/pe_k.log"
check_eq "--paired -K 250 (pair-sized batches): same stdout classes" \
	"$(cut -f1-11 "$TMP/pe_k.tsv" | cmp -s - <(cut -f1-11 "$TMP/pe.tsv") && echo same)" "same"
if grep -q 'WARNING: only' "$TMP/pe_k.log"; then pass; else fail "--paired: tiny batches warn that the insert size cannot be estimated"; fi

# --pe-trust-exact: P7's projected mate is moved onto its exact mate; nothing else changes
"$RB" $PRM --paired --pe-trust-exact --ps4g="$TMP/pe_te.ps4g" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/pe_te.tsv" 2>/dev/null
check_eq "--pe-trust-exact: P7 -> PLACED/MOVED at 6000 + EXACT/RESC" \
	"$(awk -F'\t' '$1=="P7/1"{print $3"/"$NF"@"$8} $1=="P7/2"{print $3"/"$NF}' "$TMP/pe_te.tsv" | tr '\n' ' ')" "PLACED/MOVED@6000 EXACT/RESC "
check_eq "--pe-trust-exact: every other row unchanged" \
	"$(diff <(grep -v '^P7/' "$TMP/pe.tsv") <(grep -v '^P7/' "$TMP/pe_te.tsv") >/dev/null && echo same)" "same"
check_eq "--pe-trust-exact: P7 is now one event (48)" "$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/pe_te.ps4g")" "48"
pe_err_te() { "$RB" $PRM --pe-trust-exact "$PIDX" "$PE/r1.fa" >/dev/null 2>"$TMP/pe_te_err.log"; }
pe_err_te; if [ $? -ne 0 ] && grep -q 'need --paired' "$TMP/pe_te_err.log"; then pass; else fail "--pe-trust-exact without --paired must fail"; fi

# fixed insert size
"$RB" $PRM --paired --pe-isize=400,10 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/pe_fix.tsv" 2>"$TMP/pe_fix.log"
check_eq "--pe-isize: exits 0, same classes" "$(cmp -s "$TMP/pe.tsv" "$TMP/pe_fix.tsv" && echo same)" "same"
if grep -q 'insert size (fixed) mean 400.0 sd 10.0 max 440' "$TMP/pe_fix.log"; then pass; else fail "--pe-isize: fixed insert size not reported"; fi
"$RB" $PRM --paired --pe-slack=0 --pe-isize=400,10 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/pe_s0.tsv" 2>/dev/null
check_eq "--pe-slack=0: P1's projected mate (100 bp off) is still concordant at max 440" "$(awk -F'\t' '$1=="P1/1"{print $NF}' "$TMP/pe_s0.tsv")" "CONC"

# input errors (each must exit non-zero with a message, before any output)
pe_err() { # pe_err <desc> <expected message fragment> args...
	local d="$1" m="$2"; shift 2
	"$RB" "$@" > "$TMP/pe_err.out" 2> "$TMP/pe_err.log"
	if [ $? -ne 0 ] && grep -q -- "$m" "$TMP/pe_err.log"; then pass; else fail "$d (want non-zero exit + '$m')"; cat "$TMP/pe_err.log" >&2; fi
}
printf '>x/2\nACGT\n>y/2\nACGT\n' > "$TMP/r2_badname.fa"; head -4 "$PE/r1.fa" > "$TMP/r1_two.fa"
pe_err "--paired: mate names differ" "are not mates" $PRM --paired "$PIDX" "$TMP/r1_two.fa" "$TMP/r2_badname.fa"
head -6 "$PE/r2.fa" > "$TMP/r2_three.fa"
pe_err "--paired: R2 longer than R1" "second file has more reads" $PRM --paired "$PIDX" "$TMP/r1_two.fa" "$TMP/r2_three.fa"
pe_err "--paired: R1 longer than R2" "first file has more reads" $PRM --paired "$PIDX" "$TMP/r2_three.fa" "$TMP/r1_two.fa"
head -6 "$PE/interleaved.fa" > "$TMP/il_odd.fa"
pe_err "--paired: odd interleaved file" "odd number of reads" $PRM --paired "$PIDX" "$TMP/il_odd.fa"
pe_err "--paired: three input files" "R1.fq> <R2.fq> or one interleaved" $PRM --paired "$PIDX" "$PE/r1.fa" "$PE/r2.fa" "$PE/r1.fa"
pe_err "--paired: -L has no read names" "not -L" $PRM --paired -L "$PIDX" "$PE/interleaved.fa"
pe_err "--pe-isize without --paired" "need --paired" $PRM --pe-isize=400,10 "$PIDX" "$PE/r1.fa"
pe_err "--pe-isize malformed" "MEAN,SD" $PRM --paired --pe-isize=400 "$PIDX" "$PE/r1.fa" "$PE/r2.fa"

# --pe-near-win: P5's rescued mate has Ki3's TE copy 6.5 kb from its mate; a 2 kb window drops it
"$RB" $PRM --paired --pe-near-win=2000 --ps4g-per-read="$TMP/nw.pr" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/nw.tsv" 2>/dev/null
check_eq "--pe-near-win=2000: P5's event keeps only Mo17 (Ki3's copy is 6.5 kb away)" "$(awk -F'\t' '$1=="P5"{print $4}' "$TMP/nw.pr")" "2"
check_eq "default --pe-near-win: P5's event is {Ki3,Mo17}" "$(awk -F'\t' '$1=="P5"{print $4}' "$TMP/pe.pr")" "1,2"
check_eq "--pe-near-win only changes RESC founder sets (stdout identical)" "$(cmp -s "$TMP/pe.tsv" "$TMP/nw.tsv" && echo same)" "same"

# --max-locate: refmap's per-read occurrence sample (default 256, the former fixed limit)
"$RB" $PRM --max-locate=256 --paired --ps4g="$TMP/ml256.ps4g" --npy="$TMP/ml256.npy" --ps4g-per-read="$TMP/ml256.pr" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/ml256.tsv" 2>/dev/null
check_eq "--max-locate=256 (the default) reproduces the default run exactly" \
	"$(cmp -s "$TMP/pe.tsv" "$TMP/ml256.tsv" && cmp -s "$TMP/pe.npy" "$TMP/ml256.npy" && cmp -s "$TMP/pe.pr" "$TMP/ml256.pr" && diff <(grep -v '^#Command' "$TMP/pe.ps4g") <(grep -v '^#Command' "$TMP/ml256.ps4g") >/dev/null && echo same)" "same"
"$RB" $PRM --max-locate=1 --ps4g-per-read="$TMP/ml1.pr" "$PIDX" "$PE/r1.fa" > "$TMP/ml1.tsv" 2>/dev/null
check_eq "--max-locate=1: an exact read shared by all 4 genomes carries one sampled gamete (iso00/1)" \
	"$(awk -F'\t' '$1=="iso00/1"{n=split($4,a,","); print n}' "$TMP/ml1.pr")" "1"
# with one occurrence sampled, the B73 copy can be missed: the read is then PLACED, not EXACT
check_eq "--max-locate=1: iso00/1's only sampled occurrence is an assembly copy -> PLACED" \
	"$(awk -F'\t' '$1=="iso00/1"{print $3}' "$TMP/ml1.tsv")" "PLACED"
"$RB" $PRM --max-locate=4 --ps4g-per-read="$TMP/ml4.pr" "$PIDX" "$PE/r1.fa" > "$TMP/ml4.tsv" 2>/dev/null
check_eq "--max-locate=4 (all 4 occurrences): iso00/1 is EXACT with all four gametes" \
	"$(awk -F'\t' '$1=="iso00/1"{print $3}' "$TMP/ml4.tsv")/$(awk -F'\t' '$1=="iso00/1"{n=split($4,a,","); print n}' "$TMP/ml4.pr")" "EXACT/4"
"$RB" $PRM --max-occ=-1 --max-locate=512 "$PIDX" "$PE/r1.fa" > /dev/null 2>"$TMP/ml_warn.log"
if grep -q 'max-locate=512 has no effect: --max-occ=4' "$TMP/ml_warn.log"; then pass; else fail "--max-locate under an auto --max-occ (4 taxa) warns that it cannot act"; fi
"$RB" $PRM --max-locate=512 "$PIDX" "$PE/r1.fa" > /dev/null 2>"$TMP/ml_nowarn.log"
check_eq "--max-locate with --max-occ off: no warning" "$(grep -c 'has no effect' "$TMP/ml_nowarn.log")" "0"
pe_err "--max-locate=0 rejected" "max-locate must be >= 1" $PRM --max-locate=0 "$PIDX" "$PE/r1.fa"
pe_err "--max-locate is refmap-only" "refmap only (mem/chain: use -p)" mem --max-locate=512 -p 64 "$PIDX" "$PE/r1.fa"

if [ -n "$NPY_PY" ]; then
	if "$NPY_PY" verify_ps4g_npy.py "$TMP/pe.ps4g" "$TMP/pe.npy" > "$TMP/pe_verify.log" 2>&1; then pass
	else fail "verify_ps4g_npy.py: --paired PS4G and npy disagree"; cat "$TMP/pe_verify.log" >&2; fi
fi

# --- 12. mem --paired: per-assembly concordance of the mates' SMEM hits ---
# Same fixture. A pair is CONC when both mates hit one contig on opposite strands with implied
# read starts within the insert; only those positions are printed. Fixture spans differ per
# genome, so expectations below are per contig (see make_pe_fixture.py for coordinates).
"$RB" mem --paired -p 64 -t2 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/mem_pe.tsv" 2>"$TMP/mem_pe.log"
check_eq "mem --paired exits 0" "$?" "0"
mem_cls() { awk -F'\t' -v n="$1" '$1==n{print $NF}' "$TMP/mem_pe.tsv" | sort -u | tr '\n' ' '; }
mem_pos() { awk -F'\t' -v n="$1" '$1==n{for(i=6;i<NF;++i) print $i}' "$TMP/mem_pe.tsv" | sort | tr '\n' ' '; }
check_eq "mem P2: CONC on all four genomes" "$(mem_cls P2/1)$(mem_cls P2/2)" "CONC CONC "
check_eq "mem P5: CONC, only Mo17 carries both mates (Ki3's TE copy is elsewhere)" "$(mem_pos P5/1)/$(mem_pos P5/2)" "Mo17_chr1:+:9600 /Mo17_chr1:-:10000 "
check_eq "mem P6: the duplicated mate keeps only the copy next to its mate (4 of 8 positions)" \
	"$(awk -F'\t' '$1=="P6/1"{print $4"/"$5}' "$TMP/mem_pe.tsv")" "8/4"
check_eq "mem P6: kept positions are the 11000 copy" "$(mem_pos P6/1)" "B73_chr1:+:11000 Ki3_chr1:+:12000 Mo17_chr1:+:12400 Oh43_chr1:+:11000 "
check_eq "mem P1: mates 900 bp apart on Mo17 (> max insert) -> DISC, positions unfiltered" "$(mem_cls P1/1)$(awk -F'\t' '$1=="P1/2"{print $5}' "$TMP/mem_pe.tsv")" "DISC 3"
check_eq "mem P3: junk mate has no SMEM -> SOLO" "$(mem_cls P3/1)/$(grep -c '^P3/2' "$TMP/mem_pe.tsv")" "SOLO /0"
check_eq "mem P4, P7: DISC" "$(mem_cls P4/1)$(mem_cls P7/2)" "DISC DISC "
check_eq "mem: 40 clean pairs all CONC" "$(awk -F'\t' '$1~/^iso/ && $NF!="CONC"' "$TMP/mem_pe.tsv" | wc -l | tr -d ' ')" "0"
if grep -q '47 pairs: 43 CONC, 0 RESC, 1 SOLO, 3 DISC, 0 NONE' "$TMP/mem_pe.log"; then pass; else fail "mem --paired: pair-class summary"; fi
if grep -q 'insert size from 42 pairs: mean 400.7' "$TMP/mem_pe.log"; then pass; else fail "mem --paired: insert size from whole-read SMEM pairs"; fi
"$RB" mem --paired -p 64 -t2 "$PIDX" "$PE/interleaved.fa" > "$TMP/mem_il.tsv" 2>/dev/null
check_eq "mem --paired: interleaved == R1 R2" "$(cmp -s "$TMP/mem_pe.tsv" "$TMP/mem_il.tsv" && echo same)" "same"
"$RB" mem -p 64 -t2 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/mem_se.tsv" 2>/dev/null
check_eq "mem without --paired: the same SMEM rows (files read one after another, so sort)" \
	"$(cut -f1-4 "$TMP/mem_se.tsv" | sort | cmp -s - <(cut -f1-4 "$TMP/mem_pe.tsv" | sort) && echo same)" "same"
check_eq "mem without --paired: P6/1 lists both copies (8 positions)" "$(awk -F'\t' '$1=="P6/1"{print $5}' "$TMP/mem_se.tsv")" "8"
"$RB" mem --paired --pe-isize=400,10 -p 64 -t2 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > /dev/null 2>"$TMP/mem_fix.log"
if grep -q 'insert size (fixed) mean 400.0 sd 10.0 max 440 (+0 slack)' "$TMP/mem_fix.log"; then pass; else fail "mem --pe-isize: fixed insert, no slack by default"; fi
# -p 2 locates only 2 of each SMEM's 4-8 occurrences: no mate is fully located, so nothing is filtered
"$RB" mem --paired -p 2 -t2 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/mem_p2.tsv" 2>/dev/null
check_eq "mem --paired -p 2: sampled mates cannot veto -- every row keeps all its located positions" \
	"$(awk -F'\t' 'NF>5 && $5!=NF-6' "$TMP/mem_p2.tsv" | wc -l | tr -d ' ')/$([ "$(grep -c 'CONC$' "$TMP/mem_p2.tsv")" -gt 0 ] && echo conc)" "0/conc"
pe_err "mem --paired without -p" "needs -p INT" mem --paired "$PIDX" "$PE/r1.fa" "$PE/r2.fa"
pe_err "mem --paired with --cov" "cannot be combined" mem --paired --cov -p 64 "$PIDX" "$PE/r1.fa" "$PE/r2.fa"
pe_err "mem --pe-trust-exact" "refmap only" mem --paired --pe-trust-exact -p 64 "$PIDX" "$PE/r1.fa" "$PE/r2.fa"

# --- 13. chain --paired: one event per concordant pair (mate gap <= max insert + --max-intron) ---
CPR="chain --ref-prefix=B73 -l 19 --lift=$PLIFT -t2"
"$RB" $CPR --paired --ps4g="$TMP/ch_pe.ps4g" --npy="$TMP/ch_pe.npy" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/ch_pe.tsv" 2>"$TMP/ch_pe.log"
check_eq "chain --paired exits 0" "$?" "0"
ch_row() { awk -F'\t' -v n="$1" '$1==n{print $2":"$3":"$4":"$NF}' "$TMP/ch_pe.tsv" | tr '\n' ' '; }
check_eq "chain P1: insertion mate (lift row, Ki3+Mo17) + exact mate (B73,Mo17,Oh43) -> one CONC event {Mo17} at the exact mate" \
	"$(ch_row P1)" "chr1:10300:2:CONC "
check_eq "chain P2: one CONC event named after the fragment, at the anchor's first segment" "$(ch_row P2)" "chr1:12000:0,1,2,3:CONC "
check_eq "chain P3/P5/P6: the other mate emits no chain row -> SOLO, one event" "$(ch_row P3)$(ch_row P5)$(ch_row P6)" \
	"chr1:14000:0,1,2,3:SOLO chr1:9600:0,1,2,3:SOLO chr1:11350:0,1,2,3:SOLO "
check_eq "chain P4: mates 17 kb apart -> DISC, each mate's own row" "$(ch_row P4/1)$(ch_row P4/2)" "chr1:1000:0,1,2,3:DISC chr1:18000:0,1,2,3:DISC "
check_eq "chain P7: Ki3-only lift row 10 kb from its mate -> DISC" "$(ch_row P7/1)" "chr1:16450:1:DISC "
check_eq "chain: 40 clean pairs one CONC row each" "$(grep -c '^iso[0-9]*	.*	CONC$' "$TMP/ch_pe.tsv")" "40"
if grep -q '47 pairs: 42 CONC, 0 RESC, 3 SOLO, 2 DISC, 0 NONE' "$TMP/ch_pe.log"; then pass; else fail "chain --paired: pair-class summary"; fi
if grep -q 'insert size from 41 pairs: mean 399.5' "$TMP/ch_pe.log"; then pass; else fail "chain --paired: insert size from single-segment reference chains"; fi
check_eq "chain --paired ps4g: 42 CONC + 3 SOLO + 2x2 DISC = 49 events" "$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/ch_pe.ps4g")" "49"
if [ -n "$NPY_PY" ]; then
	if "$NPY_PY" verify_ps4g_npy.py "$TMP/ch_pe.ps4g" "$TMP/ch_pe.npy" > "$TMP/ch_pe_verify.log" 2>&1; then pass
	else fail "verify_ps4g_npy.py: chain --paired PS4G and npy disagree"; cat "$TMP/ch_pe_verify.log" >&2; fi
fi
"$RB" $CPR --paired --ps4g="$TMP/ch_il.ps4g" "$PIDX" "$PE/interleaved.fa" > "$TMP/ch_il.tsv" 2>/dev/null
check_eq "chain --paired: interleaved == R1 R2" "$(cmp -s "$TMP/ch_pe.tsv" "$TMP/ch_il.tsv" && echo same)" "same"
"$RB" $CPR --paired -K 250 "$PIDX" "$PE/interleaved.fa" > "$TMP/ch_k.tsv" 2>/dev/null
check_eq "chain --paired -K 250 (pair-sized batches): same events" "$(cut -f1-4 "$TMP/ch_k.tsv" | cmp -s - <(cut -f1-4 "$TMP/ch_pe.tsv") && echo same)" "same"
"$RB" $CPR --paired --support=best "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/ch_best.tsv" 2>/dev/null
check_eq "chain --paired --support=best: P1 = intersection of the mates' best sets ({Mo17})" "$(awk -F'\t' '$1=="P1"{print $4}' "$TMP/ch_best.tsv")" "2"
# --dup-count: a collapsed pair named <frag>;x=3/1, /2 counts 3 for its one event
printf '>P2;x=3/1\n%s\n>P2;x=3/2\n%s\n' "$(awk '/^>P2\/1/{getline; print}' "$PE/r1.fa")" "$(awk '/^>P2\/2/{getline; print}' "$PE/r2.fa")" > "$TMP/ch_dup.fa"
"$RB" $CPR --paired --pe-isize=400,10 --dup-count --ps4g="$TMP/ch_dup.ps4g" "$PIDX" "$TMP/ch_dup.fa" > "$TMP/ch_dup.tsv" 2>/dev/null
check_eq "chain --paired --dup-count: one row for the collapsed pair" "$(grep -c '^P2;x=3	' "$TMP/ch_dup.tsv")" "1"
check_eq "chain --paired --dup-count: the pair event counts 3" "$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/ch_dup.ps4g")" "3"
"$RB" $CPR --ps4g="$TMP/ch_se.ps4g" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/ch_se.tsv" 2>/dev/null
check_eq "chain without --paired: one row per mate segment, no class column (P1 gives 2 rows)" \
	"$(grep -c '^P1/' "$TMP/ch_se.tsv")/$(awk -F'\t' '$1=="P2/1"{print NF}' "$TMP/ch_se.tsv")" "2/4"

# --- 14. sw --paired: per-assembly concordance of the mates' alignment positions (as mem) ---
"$RB" sw --paired -p 64 -t2 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/sw_pe.paf" 2>"$TMP/sw_pe.log"
check_eq "sw --paired exits 0" "$?" "0"
sw_tag() { awk -F'\t' -v n="$1" '$1==n{print $NF}' "$TMP/sw_pe.paf" | sort -u | tr '\n' ' '; }
sw_pos() { awk -F'\t' -v n="$1" '$1==n{s=$6":"$5":"$8; for(i=12;i<=NF;++i) if($i~/^ap:Z:/) s=s";"substr($i,6); print s}' "$TMP/sw_pe.paf"; }
check_eq "sw: every line carries a pe:Z: tag" "$(awk -F'\t' '$NF!~/^pe:Z:(CONC|DISC|SOLO|NONE)$/' "$TMP/sw_pe.paf" | wc -l | tr -d ' ')" "0"
check_eq "sw P5: CONC keeps only Mo17 (single-end primary was Ki3's TE copy)" "$(sw_pos P5/1)|$(sw_pos P5/2)" "Mo17_chr1:+:9600|Mo17_chr1:-:10000"
check_eq "sw P6: the duplicated mate keeps the 4 positions next to its mate (of 8)" \
	"$(sw_pos P6/1 | tr ';,' '\n\n' | grep -c ':\?1[12][0-9][0-9][0-9]$')/$(awk -F'\t' '$1=="P6/1"{print $15}' "$TMP/sw_pe.paf")" "4/rh:i:8"
check_eq "sw P1/P4/P7 DISC, P3 SOLO, P2 CONC" "$(sw_tag P1/1)$(sw_tag P4/2)$(sw_tag P7/1)$(sw_tag P3/1)$(sw_tag P2/2)" \
	"pe:Z:DISC pe:Z:DISC pe:Z:DISC pe:Z:SOLO pe:Z:CONC "
if grep -q '47 pairs: 43 CONC, 0 RESC, 1 SOLO, 3 DISC, 0 NONE' "$TMP/sw_pe.log"; then pass; else fail "sw --paired: pair-class summary"; fi
if grep -q 'insert size from 42 pairs: mean 400.7' "$TMP/sw_pe.log"; then pass; else fail "sw --paired: insert size from end-to-end hits"; fi
"$RB" sw --paired -p 64 -t2 "$PIDX" "$PE/interleaved.fa" > "$TMP/sw_il.paf" 2>/dev/null
check_eq "sw --paired: interleaved == R1 R2" "$(cmp -s "$TMP/sw_pe.paf" "$TMP/sw_il.paf" && echo same)" "same"
"$RB" sw -p 64 -t2 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/sw_se.paf" 2>/dev/null
check_eq "sw without --paired: no pe:Z: tag, P5/1 primary is Ki3's copy" \
	"$(grep -c 'pe:Z:' "$TMP/sw_se.paf")/$(awk -F'\t' '$1=="P5/1"{print $6":"$8}' "$TMP/sw_se.paf")" "0/Ki3_chr1:16100"
check_eq "sw --paired: DISC lines identical to single-end apart from the tag" \
	"$(grep '^P4/1	' "$TMP/sw_pe.paf" | sed 's/	pe:Z:DISC$//' | cmp -s - <(grep '^P4/1	' "$TMP/sw_se.paf") && echo same)" "same"
pe_err "sw --paired without -p" "sw --paired needs -p INT" sw --paired "$PIDX" "$PE/r1.fa" "$PE/r2.fa"
pe_err "sw --paired with --all-e2e" "cannot be combined with --all-e2e" sw --paired -p 64 --all-e2e "$PIDX" "$PE/r1.fa" "$PE/r2.fa"

# --- 15. isa + extract: coordinate-based sequence extraction ---
# Truth for the tiny fixture comes straight from the FASTA (awk substr), so these checks
# need no python. Coordinates are 0-based half-open; ':-' is the reverse complement.
fa_seq() { # fa_seq <fasta> <name> -> the whole sequence on one line
	awk -v n="$2" '/^>/{p=(substr($1,2)==n); next} p{printf "%s", $0} END{print ""}' "$1"
}
fa_sub() { # fa_sub <fasta> <name> <start> <end> [-]
	local s; s=$(fa_seq "$1" "$2" | awk -v a="$3" -v b="$4" '{print substr($0, a+1, b-a)}')
	if [ "${5:-+}" = "-" ]; then echo "$s" | rev | tr ACGTN TGCAN; else echo "$s"; fi
}
fa_rec() { # fa_rec <fasta-out> <qid> -> the record's sequence joined onto one line
	awk -v q="$2" '/^>/{p=(substr($1,2)==q); next} p{printf "%s", $0} END{print ""}' "$1"
}
FA="$DIR/pangenome.fa"

"$RB" isa -b 3 "$IDX" 2>"$TMP/isa.log"
check_eq "isa exits 0" "$?" "0"
check_eq "isa writes <idx>.isa by default" "$([ -s "$IDX.isa" ] && echo yes || echo no)" "yes"
"$RB" isa 2>/dev/null; check_eq "isa without an index prints usage and exits 1" "$?" "1"

REGS="B73_chr1:0-1 B73_chr1:599-600 B73_chr1:0-600 Oh43_chr1:100-1100 Oh43_chr1:1099-1100 Mo17_chr1:250-260:- Tx303_chr1:1099-1100:- Ki3_chr1:0-1100:- CML247_chr1:290-310:+ B97_chr1:512-777"
"$RB" extract "$IDX" $REGS > "$TMP/ext.fa" 2>"$TMP/ext.log"
check_eq "extract exits 0 (direct regions)" "$?" "0"
check_eq "extract: one record per region" "$(grep -c '^>' "$TMP/ext.fa")" "10"
nbad=0
for r in $REGS; do
	strand=+; reg=$r
	case "$r" in *:-) strand=-; reg=${r%:-} ;; *:+) reg=${r%:+} ;; esac
	ctg=${reg%:*}; rng=${reg##*:}
	want=$(fa_sub "$FA" "$ctg" "${rng%-*}" "${rng#*-}" "$strand")
	got=$(fa_rec "$TMP/ext.fa" "$r")
	[ "$got" = "$want" ] || { nbad=$((nbad+1)); echo "  mismatch $r: got $got want $want" >&2; }
done
check_eq "extract: every region equals the FASTA substring (revcomp for '-')" "$nbad" "0"
check_eq "extract: '-' of a full sequence is its reverse complement" "$(fa_rec "$TMP/ext.fa" Ki3_chr1:0-1100:-)" "$(fa_seq "$FA" Ki3_chr1 | rev | tr ACGT TGCA)"
check_eq "extract: '+' suffix is accepted and equals no suffix" "$(fa_rec "$TMP/ext.fa" CML247_chr1:290-310:+)" "$(fa_sub "$FA" CML247_chr1 290 310)"

# errors: reported per query on stderr, other queries still printed, exit status 1
"$RB" extract "$IDX" B73_chr1:0-5 Nope_chr1:0-5 B73_chr1:0-601 B73_chr1:10-10 B73_chr1:10-5 B73_chr1:abc B73_chr1:5-10:x B73_chr1:1-3 \
	> "$TMP/ext_err.fa" 2>"$TMP/ext_err.log"
check_eq "extract: input errors -> exit status 1" "$?" "1"
check_eq "extract: valid queries still written alongside errors" "$(grep -c '^>' "$TMP/ext_err.fa")" "2"
check_eq "extract: unknown contig reported" "$(grep -c "query 'Nope_chr1:0-5': unknown contig" "$TMP/ext_err.log")" "1"
check_eq "extract: past-the-end reported (no silent clamp)" "$(grep -c "query 'B73_chr1:0-601': interval extends past the contig end" "$TMP/ext_err.log")" "1"
check_eq "extract: start == end reported" "$(grep -c "'B73_chr1:10-10': empty interval (start == end)" "$TMP/ext_err.log")" "1"
check_eq "extract: start > end reported" "$(grep -c "'B73_chr1:10-5': empty interval (start > end)" "$TMP/ext_err.log")" "1"
check_eq "extract: unparsable regions reported" "$(grep -c 'cannot parse region' "$TMP/ext_err.log")" "2"
"$RB" extract --clamp "$IDX" B73_chr1:590-700 B73_chr1:700-800 > "$TMP/ext_clamp.fa" 2>"$TMP/ext_clamp.log"
check_eq "extract --clamp: an interval that is empty after clamping is still an error" "$?" "1"
check_line_in "extract --clamp: header marks a clamped interval" "$TMP/ext_clamp.fa" ">B73_chr1:590-700 clamped"
check_eq "extract --clamp: clipped to the contig end" "$(fa_rec "$TMP/ext_clamp.fa" B73_chr1:590-700)" "$(fa_sub "$FA" B73_chr1 590 600)"
"$RB" extract "$IDX" 2>/dev/null >/dev/null; check_eq "extract with no queries -> exit 1" "$?" "1"

# TSV input: header, comment, strand column, bad strand
printf 'qid\tcontig\tstart\tend\tstrand\n# a comment\nq1\tOh43_chr1\t295\t810\t-\nq2\tB73_chr1\t5\t9\t+\nq3\tB73_chr1\t5\t9\n' > "$TMP/q.tsv"
"$RB" extract -f "$TMP/q.tsv" "$IDX" > "$TMP/ext_tsv.fa" 2>/dev/null
check_eq "extract -f: exits 0" "$?" "0"
check_eq "extract -f: header line and comment skipped, 3 records" "$(grep -c '^>' "$TMP/ext_tsv.fa")" "3"
check_eq "extract -f: '-' strand column" "$(fa_rec "$TMP/ext_tsv.fa" q1)" "$(fa_sub "$FA" Oh43_chr1 295 810 -)"
check_eq "extract -f: strand column optional (+)" "$(fa_rec "$TMP/ext_tsv.fa" q3)" "$(fa_sub "$FA" B73_chr1 5 9)"
printf 'q1\tB73_chr1\t5\t9\t*\nq2\tB73_chr1\tx\t9\t+\n' | "$RB" extract -f - "$IDX" > /dev/null 2>"$TMP/ext_tsv_bad.log"
check_eq "extract -f -: bad strand / non-numeric start after line 1 -> exit 1" "$?" "1"
check_eq "extract -f: bad strand reported" "$(grep -c "strand column must be" "$TMP/ext_tsv_bad.log")" "1"

# many random queries: -t4 == -t1, line wrapping, in-memory ISA == .isa file, -I
awk 'BEGIN{srand(7); split("B73_chr1 Oh43_chr1 Mo17_chr1 Ki3_chr1",c," "); L["B73_chr1"]=600;
	for(i=0;i<300;i++){ n=c[int(rand()*4)+1]; len=(n=="B73_chr1")?600:1100; a=int(rand()*len); b=a+1+int(rand()*(len-a));
	print "r"i"\t"n"\t"a"\t"b"\t"(rand()<.5?"+":"-") }}' > "$TMP/rand.tsv"
"$RB" extract -t1 -f "$TMP/rand.tsv" "$IDX" > "$TMP/rand1.fa" 2>/dev/null
"$RB" extract -t4 -f "$TMP/rand.tsv" "$IDX" > "$TMP/rand4.fa" 2>/dev/null
check_eq "extract: -t4 output identical to -t1 (300 random queries)" "$(cmp -s "$TMP/rand1.fa" "$TMP/rand4.fa" && echo same)" "same"
nbad=$(awk -F'\t' '{print $1, $2, $3, $4, $5}' "$TMP/rand.tsv" | head -60 | while read q c a b s; do
	[ "$(fa_rec "$TMP/rand1.fa" "$q")" = "$(fa_sub "$FA" "$c" "$a" "$b" "$s")" ] || echo bad; done | wc -l | tr -d ' ')
check_eq "extract: random queries equal the FASTA (first 60 checked)" "$nbad" "0"
"$RB" extract -w 7 -f "$TMP/rand.tsv" "$IDX" > "$TMP/randw.fa" 2>/dev/null
check_eq "extract -w 7: no sequence line longer than 7" "$(awk '!/^>/ && length($0)>7' "$TMP/randw.fa" | wc -l | tr -d ' ')" "0"
check_eq "extract -w 7: same records once unwrapped" "$(awk '/^>/{if(s)print s; print; s=""; next}{s=s $0} END{print s}' "$TMP/randw.fa" | md5sum)" "$(md5sum < "$TMP/rand1.fa")"
mv "$IDX.isa" "$TMP/moved.isa"
"$RB" extract -f "$TMP/rand.tsv" "$IDX" > "$TMP/rand_lazy.fa" 2>/dev/null
check_eq "extract: no .isa -> entry points derived from the .ssa in memory, same output" "$(cmp -s "$TMP/rand1.fa" "$TMP/rand_lazy.fa" && echo same)" "same"
"$RB" extract -I "$TMP/moved.isa" -f "$TMP/rand.tsv" "$IDX" > "$TMP/rand_I.fa" 2>/dev/null
check_eq "extract -I FILE: same output" "$(cmp -s "$TMP/rand1.fa" "$TMP/rand_I.fa" && echo same)" "same"
"$RB" extract -I /nonexistent.isa "$IDX" B73_chr1:0-5 > /dev/null 2>&1
check_eq "extract -I missing file -> exit 1" "$?" "1"
mv "$TMP/moved.isa" "$IDX.isa"
check_eq "get is unchanged: sequence 0 is B73_chr1" "$("$RB" get "$IDX" 0 2>/dev/null | tail -1)" "$(fa_seq "$FA" B73_chr1)"
check_eq "get is unchanged: sequence 1 is its reverse complement" "$("$RB" get "$IDX" 1 2>/dev/null | tail -1)" "$(fa_seq "$FA" B73_chr1 | rev | tr ACGT TGCA)"

# --lift projection on the tiny fixture: every founder = B73 + a 500 bp insertion at 300
"$RB" extract --lift="$LIFT" --ref-prefix=B73 --to Oh43 --project-only "$IDX" B73_chr1:100-250 B73_chr1:250-400 B73_chr1:350-500 \
	> "$TMP/proj.tsv" 2>"$TMP/proj.log"
check_eq "extract --project-only exits 0" "$?" "0"
check_line_in "project-only: TSV header" "$TMP/proj.tsv" "$(printf 'qid\tref_contig\tref_start\tref_end\tassembly\tcontig\tstart\tend\tstrand\tstatus\tmethod\tsnap\tsnap_shift\traw_start\traw_end')"
check_line_in "project-only: collinear stretch before the insertion maps 1:1" "$TMP/proj.tsv" \
	"$(printf 'B73_chr1:100-250\tB73_chr1\t100\t250\tOh43\tOh43_chr1\t100\t250\t+\tok\tlocal,local\tsnap,snap\t0,0\tOh43_chr1:100:+\tOh43_chr1:250:+')"
check_line_in "project-only: an interval spanning the 500 bp insertion grows by 500" "$TMP/proj.tsv" \
	"$(printf 'B73_chr1:250-400\tB73_chr1\t250\t400\tOh43\tOh43_chr1\t250\t900\t+\tok\tlocal,local\tsnap,snap\t0,0\tOh43_chr1:250:+\tOh43_chr1:900:+')"
check_line_in "project-only: after the insertion, offset +500" "$TMP/proj.tsv" \
	"$(printf 'B73_chr1:350-500\tB73_chr1\t350\t500\tOh43\tOh43_chr1\t850\t1000\t+\tok\tlocal,local\tsnap,snap\t0,0\tOh43_chr1:850:+\tOh43_chr1:1000:+')"
"$RB" extract --lift="$LIFT" --ref-prefix=B73 --to B73 --project-only "$IDX" B73_chr1:10-20 > "$TMP/proj_id.tsv" 2>/dev/null
check_line_in "project-only: the reference itself is the identity" "$TMP/proj_id.tsv" \
	"$(printf 'B73_chr1:10-20\tB73_chr1\t10\t20\tB73\tB73_chr1\t10\t20\t+\tok\tidentity,identity\tidentity,identity\t0,0\tB73_chr1:10:+\tB73_chr1:20:+')"
"$RB" extract --lift="$LIFT" --ref-prefix=B73 --to Oh43 "$IDX" B73_chr1:250-400 > "$TMP/proj.fa" 2>/dev/null
check_line_in "extract --lift: FASTA header carries the projected and the reference interval" "$TMP/proj.fa" ">B73_chr1:250-400 Oh43_chr1:250-900:+ ref=B73_chr1:250-400 snap=snap,snap"
check_eq "extract --lift: sequence = the founder at the projected interval" "$(fa_rec "$TMP/proj.fa" B73_chr1:250-400)" "$(fa_sub "$FA" Oh43_chr1 250 900)"
"$RB" extract --lift="$LIFT" --ref-prefix=B73 --to Oh43 --lift-local-win=0 --project-only "$IDX" B73_chr1:100-250 > "$TMP/proj_med.tsv" 2>/dev/null
check_eq "extract --lift-local-win=0: falls back to refmap's wide median" "$(awk -F'\t' 'NR==2{print $11}' "$TMP/proj_med.tsv")" "median,median"
"$RB" extract --lift="$LIFT" --ref-prefix=B73 --to Nope "$IDX" B73_chr1:0-5 > /dev/null 2>&1
check_eq "extract --to unknown assembly -> exit 1" "$?" "1"
"$RB" extract --project-only "$IDX" B73_chr1:0-5 > /dev/null 2>&1
check_eq "extract --project-only without --lift -> exit 1" "$?" "1"
"$RB" extract --lift="$LIFT" --to Oh43 "$IDX" B73_chr1:0-5 > /dev/null 2>&1
check_eq "extract --lift without --ref-prefix -> exit 1" "$?" "1"
"$RB" extract --lift="$LIFT" --ref-prefix=B73 --to Oh43 --project-only "$IDX" B73_chr1:0-5:- Oh43_chr1:0-5 > "$TMP/proj_bad.tsv" 2>"$TMP/proj_bad.log"
check_eq "extract --lift: strand suffix / non-reference contig -> exit 1" "$?" "1"
check_eq "extract --lift: input errors still get a TSV row" "$(awk -F'\t' 'NR>1 && $10 ~ /^input_error/' "$TMP/proj_bad.tsv" | wc -l | tr -d ' ')" "2"

# inverted and split founders: projection decides the strand, and refuses to guess
awk 'BEGIN{srand(3); s=""; for(i=0;i<3000;i++) s=s substr("ACGT",int(rand()*4)+1,1);
	print ">B73_chr1"; print s; print ">Fwd_chr1"; print s; print ">Spl_a"; print substr(s,1,1500); print ">Spl_b"; print substr(s,1501);
	t=""; for(i=0;i<3000;i++) t=t substr("ACGT",int(rand()*4)+1,1); print ">Far_chr1"; print t}' > "$TMP/inv.fa"
fa_seq "$TMP/inv.fa" B73_chr1 | rev | tr ACGT TGCA | awk '{print ">Inv_chr1"; print}' >> "$TMP/inv.fa"
"$RB" build -d -o "$TMP/inv.fmd" "$TMP/inv.fa" 2>/dev/null && "$RB" ssa -s4 -o "$TMP/inv.fmd.ssa" "$TMP/inv.fmd" 2>/dev/null
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n"\t"l}' "$TMP/inv.fa" | gzip > "$TMP/inv.fmd.len.gz"
"$RB" lift --ref-prefix=B73 -k 31 -s 50 -o "$TMP/inv.lift" "$TMP/inv.fmd" "$TMP/inv.fa" 2>/dev/null
"$RB" isa -b 4 "$TMP/inv.fmd" 2>/dev/null
printf 'qid\tref_contig\tref_start\tref_end\tassembly\nfwd\tB73_chr1\t1000\t1500\tFwd\ninv\tB73_chr1\t1000\t1500\tInv\nsplit\tB73_chr1\t1000\t2000\tSpl\nfar\tB73_chr1\t1000\t1500\tFar\n' > "$TMP/inv_q.tsv"
"$RB" extract --lift="$TMP/inv.lift" --lift-k 31 --ref-prefix=B73 --project-only -f "$TMP/inv_q.tsv" "$TMP/inv.fmd" > "$TMP/inv_proj.tsv" 2>"$TMP/inv_proj.log"
check_eq "extract --project-only: projection failures do not set the exit status" "$?" "0"
check_line_in "projection: an identical founder maps 1:1" "$TMP/inv_proj.tsv" "$(printf 'fwd\tB73_chr1\t1000\t1500\tFwd\tFwd_chr1\t1000\t1500\t+\tok\tlocal,local\tsnap,snap\t0,0\tFwd_chr1:1000:+\tFwd_chr1:1500:+')"
check_line_in "projection: a reverse-complemented founder maps to [L-end, L-start) on '-'" "$TMP/inv_proj.tsv" "$(printf 'inv\tB73_chr1\t1000\t1500\tInv\tInv_chr1\t1500\t2000\t-\tok\tlocal,local\tsnap,snap\t0,0\tInv_chr1:2000:-\tInv_chr1:1500:-')"
check_eq "projection: ends on different contigs -> explicit failure, no guess" "$(awk -F'\t' '$1=="split"{print $6"|"$10}' "$TMP/inv_proj.tsv")" ".|projection_failed: start and end project to different contigs"
check_eq "projection: no anchors -> explicit failure" "$(awk -F'\t' '$1=="far"{print $6"|"$10}' "$TMP/inv_proj.tsv")" ".|projection_failed: no confident projection for the start"
check_eq "projection failures are also reported on stderr" "$(grep -c 'projection failed' "$TMP/inv_proj.log")" "2"
"$RB" extract --lift="$TMP/inv.lift" --lift-k 31 --ref-prefix=B73 -f "$TMP/inv_q.tsv" "$TMP/inv.fmd" > "$TMP/inv_proj.fa" 2>/dev/null
check_eq "extract --lift: only the projected queries get a FASTA record" "$(grep -c '^>' "$TMP/inv_proj.fa")" "2"
check_eq "extract --lift: an inverted founder's '-' extraction reads in reference orientation" \
	"$(fa_rec "$TMP/inv_proj.fa" inv)" "$(fa_sub "$TMP/inv.fa" B73_chr1 1000 1500)"
# snapping repairs a wrong --lift-k on the inverted founder; --no-snap shows the raw projection
"$RB" extract --lift="$TMP/inv.lift" --lift-k 1 --ref-prefix=B73 --project-only -f "$TMP/inv_q.tsv" "$TMP/inv.fmd" > "$TMP/inv_k1.tsv" 2>/dev/null
check_eq "snap: an inverted locus projected with the wrong k is snapped back to the homologous bases" \
	"$(awk -F'\t' '$1=="inv"{print $6":"$7"-"$8":"$9" "$12" "$13}' "$TMP/inv_k1.tsv")" "Inv_chr1:1500-2000:- snap,snap 30,30"
"$RB" extract --lift="$TMP/inv.lift" --lift-k 1 --no-snap --ref-prefix=B73 --project-only -f "$TMP/inv_q.tsv" "$TMP/inv.fmd" > "$TMP/inv_k1_nosnap.tsv" 2>/dev/null
check_eq "--no-snap: the raw projection (off by k-1 = 30 here), labelled proj" \
	"$(awk -F'\t' '$1=="inv"{print $6":"$7"-"$8":"$9" "$12" "$13}' "$TMP/inv_k1_nosnap.tsv")" "Inv_chr1:1470-1970:- proj,proj 0,0"
check_eq "--no-snap: 15 columns on every row" "$(awk -F'\t' 'NR>1{print NF}' "$TMP/inv_k1_nosnap.tsv" | sort -u)" "15"
# raw_start / raw_end: the unsnapped per-end projection, also on failed rows
check_eq "raw: '-' locus, forward fenceposts in reference-end order (interval = [raw_end, raw_start))" \
	"$(awk -F'\t' '$1=="inv"{print $14" "$15}' "$TMP/inv_k1_nosnap.tsv")" "Inv_chr1:1970:- Inv_chr1:1470:-"
check_eq "raw: a failed row (ends on different contigs) still reports each end's raw projection" \
	"$(awk -F'\t' '$1=="split"{print $10" | "$14" "$15}' "$TMP/inv_k1_nosnap.tsv")" "projection_failed: start and end project to different contigs | Spl_a:1000:+ Spl_b:500:+"
check_eq "raw: an end that did not project is '.'" "$(awk -F'\t' '$1=="far"{print $14" "$15}' "$TMP/inv_k1_nosnap.tsv")" ". ."
check_eq "raw: snapping does not change the raw columns" "$(cut -f1,14,15 "$TMP/inv_k1.tsv")" "$(cut -f1,14,15 "$TMP/inv_k1_nosnap.tsv")"
"$RB" extract --lift="$TMP/inv.lift" --snap-flank=8 --ref-prefix=B73 --project-only -f "$TMP/inv_q.tsv" "$TMP/inv.fmd" > /dev/null 2>&1
check_eq "--snap-flank below the minimum aligned length -> exit 1" "$?" "1"
# projected-span sanity check (--max-span-excess / --max-span-ratio, after snapping):
# Ins = B73[0,50k) + 60 kb insertion + B73[50k,100k); Clp = the first 112 kb of Ins
awk 'BEGIN{srand(5); s=""; for(i=0;i<100000;i++) s=s substr("ACGT",int(rand()*4)+1,1); x=""; for(i=0;i<60000;i++) x=x substr("ACGT",int(rand()*4)+1,1);
	ins=substr(s,1,50000) x substr(s,50001); print ">B73_chr1"; print s; print ">Ins_chr1"; print ins; print ">Clp_chr1"; print substr(ins,1,112000)}' > "$TMP/span.fa"
"$RB" build -d -o "$TMP/span.fmd" "$TMP/span.fa" 2>/dev/null && "$RB" ssa -s4 -o "$TMP/span.fmd.ssa" "$TMP/span.fmd" 2>/dev/null
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n"\t"l}' "$TMP/span.fa" | gzip > "$TMP/span.fmd.len.gz"
"$RB" lift --ref-prefix=B73 -k 31 -s 50 -o "$TMP/span.lift" "$TMP/span.fmd" "$TMP/span.fa" 2>/dev/null
"$RB" isa -b 6 "$TMP/span.fmd" 2>/dev/null
span() { # span <extra options...> -> "status-or-interval" for the two Ins queries and the Clp one
	"$RB" extract --lift="$TMP/span.lift" --lift-k 31 --ref-prefix=B73 --project-only "$@" \
		-f "$TMP/span_q.tsv" "$TMP/span.fmd" 2>/dev/null | awk -F'\t' 'NR>1{printf "%s=%s ", $1, ($10 ~ /^ok/? $6":"$7"-"$8":"$10 : $10)}'
}
printf 'trip\tB73_chr1\t49000\t51000\tIns\nplausible\tB73_chr1\t30000\t70000\tIns\nclamped\tB73_chr1\t49000\t60000\tClp\n' > "$TMP/span_q.tsv"
check_eq "span check: 2 kb -> 62 kb fails, 40 kb -> 100 kb (big but plausible insertion) passes, a clamped 63 kb span fails" "$(span)" \
	"trip=projection_failed: projected span implausibly long (62000 bp for 2000 bp) plausible=Ins_chr1:30000-130000:ok clamped=projection_failed: projected span implausibly long (63000 bp for 11000 bp) "
check_eq "span check: --max-span-excess=0 turns it off" "$(span --max-span-excess=0)" \
	"trip=Ins_chr1:49000-111000:ok plausible=Ins_chr1:30000-130000:ok clamped=Clp_chr1:49000-112000:ok_clamped "
check_eq "span check: --max-span-ratio=0 turns it off" "$(span --max-span-ratio=0)" \
	"trip=Ins_chr1:49000-111000:ok plausible=Ins_chr1:30000-130000:ok clamped=Clp_chr1:49000-112000:ok_clamped "
check_eq "span check: BOTH conditions needed (ratios 31/5.7 < 40; excesses 60/52 kb < 70 kb)" "$(span --max-span-ratio=40) $(span --max-span-excess=70000)" \
	"trip=Ins_chr1:49000-111000:ok plausible=Ins_chr1:30000-130000:ok clamped=Clp_chr1:49000-112000:ok_clamped  trip=Ins_chr1:49000-111000:ok plausible=Ins_chr1:30000-130000:ok clamped=Clp_chr1:49000-112000:ok_clamped "
check_eq "span check: also applies with --no-snap" "$(span --no-snap | cut -d' ' -f1-2)" \
	"trip=projection_failed: projected"
"$RB" extract --lift="$TMP/span.lift" --lift-k 31 --ref-prefix=B73 -f "$TMP/span_q.tsv" "$TMP/span.fmd" > "$TMP/span.fa.out" 2>"$TMP/span.log"
check_eq "span check: exit status unchanged (0), only the plausible query gets a record" "$?:$(grep '^>' "$TMP/span.fa.out" | cut -d' ' -f1 | tr '\n' ' ')" "0:>plausible "
check_eq "span check: failures reported on stderr" "$(grep -c 'projection failed: projected span implausibly long' "$TMP/span.log")" "2"
"$RB" extract --lift="$TMP/span.lift" --ref-prefix=B73 --max-span-ratio=-1 -f "$TMP/span_q.tsv" "$TMP/span.fmd" > /dev/null 2>&1
check_eq "span check: a negative value is an error" "$?" "1"

# boundary consistency: [5000,m) and [m,16000) projected into the same founder must meet
# at m (end of the left piece == start of the right piece), except for founder bases
# inserted exactly at m, which belong to neither piece (truth convention).
#   Del = B73 minus [9000,12000); Ins = 500 bp inserted at 10000; Rep = [9000,12000)
#   replaced by 2 kb of other sequence; Div = every 3rd base of [9930,10000) changed (a
#   low-identity left flank at m = 10000); Inv = the reverse complement of Del
awk 'function rnd(n,  s,i){s=""; for(i=0;i<n;i++) s=s substr("ACGT",int(rand()*4)+1,1); return s}
function rc(s,  t,i,c){t=""; for(i=length(s);i>0;i--){c=substr(s,i,1); t=t (c=="A"?"T":c=="C"?"G":c=="G"?"C":"A")} return t}
function mut(s,  t,i,c){t=""; for(i=1;i<=length(s);i++){c=substr(s,i,1); if(i%3==0) c=(c=="A"?"C":"A"); t=t c} return t}
BEGIN{srand(11); r=rnd(20000);
	print ">B73_chr1"; print r;
	print ">Del_chr1"; print substr(r,1,9000) substr(r,12001);
	print ">Ins_chr1"; print substr(r,1,10000) rnd(500) substr(r,10001);
	print ">Rep_chr1"; print substr(r,1,9000) rnd(2000) substr(r,12001);
	print ">Div_chr1"; print substr(r,1,9930) mut(substr(r,9931,70)) substr(r,10001);
	print ">Inv_chr1"; print rc(substr(r,1,9000) substr(r,12001)) }' > "$TMP/junc.fa"
"$RB" build -d -o "$TMP/junc.fmd" "$TMP/junc.fa" 2>/dev/null && "$RB" ssa -s4 -o "$TMP/junc.fmd.ssa" "$TMP/junc.fmd" 2>/dev/null
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n"\t"l}' "$TMP/junc.fa" | gzip > "$TMP/junc.fmd.len.gz"
"$RB" lift --ref-prefix=B73 -k 31 -s 50 -o "$TMP/junc.lift" "$TMP/junc.fmd" "$TMP/junc.fa" 2>/dev/null
"$RB" isa -b 6 "$TMP/junc.fmd" 2>/dev/null
{ printf 'qid\tref_contig\tref_start\tref_end\tassembly\n'
  for A in Del Ins Rep Div Inv; do for m in 10000 9000 12000 9010 11990 9990; do
	printf '%s|%s|L\tB73_chr1\t5000\t%s\t%s\n%s|%s|R\tB73_chr1\t%s\t16000\t%s\n' $A $m $m $A $A $m $m $A; done; done; } > "$TMP/junc_q.tsv"
junc() { # junc <extra options> -> one "founder|m:junction_offset" per split, sorted
	"$RB" extract --lift="$TMP/junc.lift" --lift-k 31 --ref-prefix=B73 --project-only "$@" -f "$TMP/junc_q.tsv" "$TMP/junc.fmd" 2>/dev/null |
	awk -F'\t' 'NR>1{split($1,k,"|"); key=k[1]"|"k[2]; ok=($10 ~ /^ok/); if(k[3]=="L"){Ls[key]=$7; Le[key]=$8; lo[key]=ok} else {Rs[key]=$7; Re[key]=$8; sd[key]=$9; ro[key]=ok}}
		END{for(key in Ls) if(lo[key] && ro[key]) print key":"((sd[key]=="+")? Rs[key]-Le[key] : Ls[key]-Re[key]); else print key":failed"}' | sort | tr '\n' ' '
}
J=$(junc)
check_eq "boundary consistency (snap): every split meets at m; only the 500 bp inserted at m is between the pieces" "$J" \
	"Del|10000:0 Del|11990:0 Del|12000:0 Del|9000:0 Del|9010:0 Del|9990:0 Div|10000:0 Div|11990:0 Div|12000:0 Div|9000:0 Div|9010:0 Div|9990:0 Ins|10000:500 Ins|11990:0 Ins|12000:0 Ins|9000:0 Ins|9010:0 Ins|9990:0 Inv|10000:0 Inv|11990:failed Inv|12000:failed Inv|9000:0 Inv|9010:0 Inv|9990:0 Rep|10000:0 Rep|11990:0 Rep|12000:0 Rep|9000:0 Rep|9010:0 Rep|9990:0 "
check_eq "boundary consistency (--no-snap): the lift projection of m is shared too" "$(junc --no-snap | tr ' ' '\n' | grep -v ':0$' | grep . | tr '\n' ' ')" \
	"Inv|11990:failed Inv|12000:failed "
"$RB" extract --lift="$TMP/junc.lift" --lift-k 31 --ref-prefix=B73 --project-only -f "$TMP/junc_q.tsv" "$TMP/junc.fmd" 2>/dev/null > "$TMP/junc.tsv"
check_eq "junction: a deletion containing m -> both pieces at the junction (Del 10000: left end 9000, right start 9000)" \
	"$(awk -F'\t' '$1=="Del|10000|L"{e=$8} $1=="Del|10000|R"{s=$7} END{print e" "s}' "$TMP/junc.tsv")" "9000 9000"
check_eq "junction: a replacement containing m -> the replacement goes to the right piece" \
	"$(awk -F'\t' '$1=="Rep|10000|L"{e=$8} $1=="Rep|10000|R"{s=$7} END{print e" "s}' "$TMP/junc.tsv")" "9000 9000"
check_eq "junction: an insertion at m belongs to neither piece (truth convention): left end 10000, right start 10500" \
	"$(awk -F'\t' '$1=="Ins|10000|L"{e=$8} $1=="Ins|10000|R"{s=$7} END{print e" "s}' "$TMP/junc.tsv")" "10000 10500"
check_eq "junction: low-identity left flank -> both sides placed by the right flank (end labelled snap_x)" \
	"$(awk -F'\t' '$1=="Div|10000|L"{split($12,a,","); e=$8" "a[2]} $1=="Div|10000|R"{split($12,a,","); s=$7" "a[1]} END{print e" | "s}' "$TMP/junc.tsv")" "10000 snap_x | 10000 snap"
check_eq "junction: '-' strand, deletion containing m (Inv: reference 9000 = founder 8000)" \
	"$(awk -F'\t' '$1=="Inv|10000|L"{print $7" "$9} $1=="Inv|10000|R"{print $8" "$9}' "$TMP/junc.tsv" | tr '\n' ' ')" "8000 - 8000 - "

"$RB" extract -I "$TMP/inv.fmd.isa" "$IDX" B73_chr1:0-5 > /dev/null 2>"$TMP/ext_wrongisa.log"
check_eq "extract: an .isa from another index is rejected" "$(grep -c 'not built from this index' "$TMP/ext_wrongisa.log")" "1"

# the shared simulated fixture (simulate_pangenome.py), scaled down: SNPs, small and
# large indels, a multi-copy element; needs numpy for the simulator and the checker
if [ -n "$NPY_PY" ]; then
	SIM="$TMP/sim"
	"$NPY_PY" simulate_pangenome.py --out "$SIM" --seed 7 --chrom-lens 40000 25000 --founders Oh43 Mo17 Ki3 \
		--n-direct 150 --n-ref 150 --window 2000 --te-copies 3 --large-rate 5e-5 > "$TMP/sim.log" 2>&1
	check_eq "simulated fixture generated" "$?" "0"
	"$RB" build -d -o "$SIM/p.fmd" "$SIM/pangenome.fa" 2>/dev/null && "$RB" ssa -s4 -o "$SIM/p.fmd.ssa" "$SIM/p.fmd" 2>/dev/null
	awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n"\t"l}' "$SIM/pangenome.fa" | gzip > "$SIM/p.fmd.len.gz"
	"$RB" isa -b 6 "$SIM/p.fmd" 2>/dev/null
	"$RB" lift --ref-prefix=B73 -s 200 -o "$SIM/p.lift" "$SIM/p.fmd" "$SIM/B73.fa" 2>/dev/null
	"$RB" extract -f "$SIM/direct_queries.tsv" "$SIM/p.fmd" > "$SIM/direct.fa" 2>/dev/null
	check_eq "sim: extract exits 0 on the direct queries (incl. edge cases)" "$?" "0"
	"$RB" extract --lift="$SIM/p.lift" --ref-prefix=B73 --project-only -f "$SIM/ref_queries.tsv" "$SIM/p.fmd" > "$SIM/proj.tsv" 2>/dev/null
	"$RB" extract --lift="$SIM/p.lift" --ref-prefix=B73 --no-snap --project-only -f "$SIM/ref_queries.tsv" "$SIM/p.fmd" > "$SIM/proj_nosnap.tsv" 2>/dev/null
	"$RB" extract --lift="$SIM/p.lift" --ref-prefix=B73 --no-snap -f "$SIM/ref_queries.tsv" "$SIM/p.fmd" > "$SIM/proj_nosnap.fa" 2>/dev/null
	check_eq "sim: raw_start/raw_end reproduce every successful --no-snap interval" \
		"$(awk -F'\t' 'NR>1 && $10 ~ /^ok$/{n++; split($14,a,":"); split($15,b,":"); iv=($9=="+")? a[2]"-"b[2] : b[2]"-"a[2]; if(iv != $7"-"$8 || a[1] != $6 || a[3] != $9) bad++} END{print (n>0), bad+0}' "$SIM/proj_nosnap.tsv")" "1 0"
	"$RB" extract --lift="$SIM/p.lift" --ref-prefix=B73 -f "$SIM/ref_queries.tsv" "$SIM/p.fmd" > "$SIM/proj.fa" 2>/dev/null
	# hard: every direct query exact; every projected record exact at its projected interval;
	# without snapping (lift anchor density limits it): >= 85% within 100 bp at both ends;
	# with snapping (default): >= 90% of intervals base-exact and >= 97% within 5 bp
	if "$NPY_PY" check_extract_fixture.py "$SIM" "$SIM/direct.fa" "$SIM/proj_nosnap.tsv" "$SIM/proj_nosnap.fa" --min-proj-within 0.85 100 > "$TMP/sim_check_nosnap.log" 2>&1; then
		pass
	else
		fail "simulated fixture check (--no-snap) failed; see $TMP/sim_check_nosnap.log"; cat "$TMP/sim_check_nosnap.log" >&2
	fi
	if "$NPY_PY" check_extract_fixture.py "$SIM" "$SIM/direct.fa" "$SIM/proj.tsv" "$SIM/proj.fa" --min-proj-exact 0.90 --min-proj-within 0.97 5 > "$TMP/sim_check.log" 2>&1; then
		pass
	else
		fail "simulated fixture check (snap) failed; see $TMP/sim_check.log"; cat "$TMP/sim_check.log" >&2
	fi
	# X -> X switches: each reference query split at its midpoint, both halves into the same
	# founder; the junction must equal the truth gap (0 unless bases were inserted at m)
	if "$NPY_PY" check_extract_junctions.py "$SIM" "$RB" "$SIM/p.fmd" "$SIM/p.lift" --min-consistent 0.99 > "$TMP/sim_junc.log" 2>&1; then
		pass
	else
		fail "simulated fixture junction check failed; see $TMP/sim_junc.log"; cat "$TMP/sim_junc.log" >&2
	fi
	# boundaries strictly inside >= 2 bp deletions / exactly at insertions: both pieces must land
	# on the true junction (or an equivalent placement of the same deletion)
	if "$NPY_PY" check_extract_boundaries.py "$SIM" "$RB" "$SIM/p.fmd" "$SIM/p.lift" --flank 1500 --min-del 0.9 --min-ins 0.95 \
		> "$TMP/sim_bound.log" 2>&1; then
		pass
	else
		fail "simulated fixture boundary check failed; see $TMP/sim_bound.log"; cat "$TMP/sim_bound.log" >&2
	fi
else
	echo "SKIP: simulated-pangenome extract check needs a python3 with numpy" >&2
fi

# --- 16. refmap error-profile / span filters (--err-*, --max-ref-span, --pe-drop-disc) ---
# docs/examples/err/ (make_err_fixture.py): 150 bp B73 reads hand-edited to a known number of
# events, on the --paired fixture index. Every region used is identical in all four genomes.
ERR="$DIR/err"; ERM="refmap --ref-prefix=B73 --lift=$PLIFT -t2"
"$RB" $ERM --err-stats --ps4g="$TMP/err_off.ps4g" "$PIDX" "$ERR/se.fa" > "$TMP/err_se.tsv" 2>"$TMP/err_se.log"
check_eq "--err-stats exits 0" "$?" "0"
check_eq "--err-stats: three extra columns (14)" "$(awk -F'\t' '{print NF}' "$TMP/err_se.tsv" | sort -u | tr '\n' ' ')" "14 "
check_eq "events: exact 0, subs 1/2/3, 1-bp insertion 1, 1-bp deletion 1, end substitutions 1/1" \
	"$(awk -F'\t' '{printf "%s=%s ", $1, $12}' "$TMP/err_se.tsv")" "E0=0 E1=1 E2=2 E3=3 I1=1 D1=1 L1=1 R1=1 "
"$RB" $ERM --err-stats --err-max-events=1 --ps4g="$TMP/err_k1.ps4g" --ps4g-per-read="$TMP/err_k1.pr" "$PIDX" "$ERR/se.fa" > "$TMP/err_k1.tsv" 2>"$TMP/err_k1.log"
check_eq "--err-max-events=1: E2 and E3 FILTERED (reason e), the rest kept" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/err_k1.tsv")" "E2/e E3/e "
check_eq "--err-max-events=1: PS4G total 8 -> 6, per-read file 6 events" \
	"$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/err_off.ps4g") $(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/err_k1.ps4g") $(($(wc -l < "$TMP/err_k1.pr") - 1))" "8 6 6"
if grep -q 'FILTERED reads: 2 by events (> 1)' "$TMP/err_k1.log"; then pass; else fail "--err-max-events: FILTERED summary not logged"; fi
"$RB" $ERM --err-stats --err-max-events=2 --paired --ps4g="$TMP/err_pe.ps4g" "$PIDX" "$ERR/r1.fa" "$ERR/r2.fa" > "$TMP/err_pe.tsv" 2>/dev/null
check_eq "--paired --err-max-events=2 is per pair (sum): only Q3 (2+1) FILTERED, both mates" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s ", $1}' "$TMP/err_pe.tsv")" "Q3/1 Q3/2 "
check_eq "--paired --err-max-events=2: 3 pair events left" "$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/err_pe.ps4g")" "3"
"$RB" $ERM --paired --err-max-events=auto --err-hist="$TMP/err.hist" "$PIDX" "$ERR/r1.fa" "$ERR/r2.fa" > "$TMP/err_auto.tsv" 2>"$TMP/err_auto.log"
check_eq "--err-max-events=auto exits 0" "$?" "0"
check_eq "--err-hist: read and pair histograms (4 pairs: one each of 0..3 events per pair)" \
	"$(grep -c '^#unit=' "$TMP/err.hist") $(awk -F'\t' '$1=="pair" && $2 ~ /^[0-3]$/{printf "%s ", $3}' "$TMP/err.hist")" "2 1 1 1 1 "
check_eq "--err-hist: read histogram = 8 mates, 3 with 0 events, 4 with 1, 1 with 2" \
	"$(awk -F'\t' '$1=="read"{n+=$3; if($2 ~ /^[0-2]$/) printf "%s ", $3} END{print n}' "$TMP/err.hist")" "3 4 1 8"
"$RB" $ERM --err-stats --paired --err-max-events=5 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/err_junk.tsv" 2>/dev/null
check_eq "--paired: a mate with no exact core at all (P3's junk) counts as the cap: P3 FILTERED" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/err_junk.tsv")" "P3/1/e "
# span: P4 (exact mates 17 kb apart) and P7 (Ki3-only mate projecting 10 kb from its mate) are DISC
"$RB" $ERM --err-stats --paired --max-ref-span=5000 --ps4g="$TMP/span_pe.ps4g" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/span_pe.tsv" 2>/dev/null
check_eq "--paired --max-ref-span=5000: the two DISC pairs FILTERED (reason S); CONC/RESC/SOLO kept" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/span_pe.tsv")" "P4/1/S P4/2/S P7/1/S P7/2/S "
check_eq "--paired --max-ref-span=5000: PS4G 49 -> 45 (two events per DISC pair gone)" "$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/span_pe.ps4g")" "45"
"$RB" $ERM --err-stats --paired --pe-drop-disc "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/disc_pe.tsv" 2>/dev/null
check_eq "--pe-drop-disc: both DISC pairs FILTERED (reason D)" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/disc_pe.tsv")" "P4/1/D P4/2/D P7/1/D P7/2/D "
"$RB" $ERM --err-stats --max-ref-span=5000 "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/span_se.tsv" 2>/dev/null
check_eq "single-end --max-ref-span=5000: P5/1 (projections 6.9 kb apart) and P6/1 (B73 copies 8.1 kb apart)" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s/%s ", $1, $13, $14}' "$TMP/span_se.tsv")" "P5/1/6900/S P6/1/8100/S "
"$RB" $ERM --paired "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/err_none.tsv" 2>/dev/null
check_eq "filters off: stdout identical to the plain --paired run" "$(cmp -s "$TMP/err_none.tsv" "$TMP/pe.tsv" && echo same)" "same"
"$RB" chain --ref-prefix=B73 --err-max-events=2 "$PIDX" "$ERR/se.fa" > /dev/null 2>"$TMP/err_e1.log"
check_eq "--err-max-events on chain is an error" "$?$(grep -c 'apply to refmap only' "$TMP/err_e1.log")" "11"
"$RB" $ERM --err-max-events=auto "$PIDX" - < "$ERR/se.fa" > /dev/null 2>"$TMP/err_e2.log"
check_eq "--err-max-events=auto on stdin is an error" "$?$(grep -c 'not stdin' "$TMP/err_e2.log")" "11"
# every input counts, not just the first: --paired R2 from stdin used to be eaten by the
# calibration pre-pass (the main pass then failed with "the first file has more reads")
"$RB" $ERM --err-max-events=auto --paired "$PIDX" "$PE/r1.fa" - < "$PE/r2.fa" > /dev/null 2>"$TMP/err_e2p.log"
check_eq "--paired --err-max-events=auto with R2 on stdin is an error" "$?$(grep -c 'not stdin' "$TMP/err_e2p.log")" "11"
"$RB" $ERM --err-hist="$TMP/err_e2h.tsv" "$PIDX" "$ERR/se.fa" - < "$ERR/se.fa" > /dev/null 2>"$TMP/err_e2h.log"
check_eq "--err-hist with a trailing stdin input is an error" "$?$(grep -c 'not stdin' "$TMP/err_e2h.log")" "11"
"$RB" $ERM --pe-drop-disc "$PIDX" "$ERR/se.fa" > /dev/null 2>"$TMP/err_e3.log"
check_eq "--pe-drop-disc without --paired is an error" "$?" "1"

# --- 16b. edit mode (--err-noclip/--err-clip-reject/--err-cigar/--min-match-frac) ---
# docs/examples/edit/ (make_edit_fixture.py): expected.tsv lists each read's edits, '=' bases and
# extended CIGAR: 0/1/2 substitutions, 1- and 3-bp insertions/deletions, end-base substitutions,
# contig-end overhangs of 1/5/20 bp at both ends of every genome.
ED="$DIR/edit"
"$RB" $ERM --err-stats --err-cigar "$PIDX" "$ED/se.fa" > "$TMP/ed_se.tsv" 2>/dev/null
check_eq "edit mode: --err-stats gains match_frac, --err-cigar the CIGAR (16 columns)" "$(awk -F'\t' '{print NF}' "$TMP/ed_se.tsv" | sort -u | tr '\n' ' ')" "16 "
check_eq "edit mode: edits and CIGAR of every fixture read match expected.tsv" \
	"$(awk -F'\t' '{printf "%s %s %s\n", $1, $12, $16}' "$TMP/ed_se.tsv")" "$(awk -F'\t' 'NR>1{printf "%s %s %s\n", $1, $3, $5}' "$ED/expected.tsv")"
check_eq "edit mode: match_frac = '=' bases / 150" \
	"$(awk -F'\t' '{printf "%s %s\n", $1, $15}' "$TMP/ed_se.tsv")" "$(awk -F'\t' 'NR>1{printf "%s %.4f\n", $1, $4/150}' "$ED/expected.tsv")"
"$RB" $ERM --err-stats "$PIDX" "$ED/se.fa" > "$TMP/ed_legacy.tsv" 2>/dev/null
check_eq "legacy events (no edit flag): an overhang is one event, a 3-bp indel 8 / cap" \
	"$(awk -F'\t' '$1 ~ /^(OR20|OL20|I3|D3)$/{printf "%s=%s ", $1, $12}' "$TMP/ed_legacy.tsv")" "I3=8 D3=20 OR20=1 OL20=1 "
"$RB" $ERM --err-stats --err-noclip --err-max-events=1 "$PIDX" "$ED/se.fa" > "$TMP/ed_k1.tsv" 2>/dev/null
check_eq "--err-noclip --err-max-events=1: every read with > 1 edit FILTERED (e)" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/ed_k1.tsv")" "S2/e I3/e D3/e OR5/e OR20/e OL5/e OL20/e "
"$RB" $ERM --err-stats --err-clip-reject "$PIDX" "$ED/se.fa" > "$TMP/ed_clip.tsv" 2>/dev/null
check_eq "--err-clip-reject: every contig-end overhang FILTERED (C)" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/ed_clip.tsv")" "OR1/C OR5/C OR20/C OL1/C OL5/C OL20/C "
"$RB" $ERM --err-stats --min-match-frac=0.99 --ps4g="$TMP/ed_mf.ps4g" "$PIDX" "$ED/se.fa" > "$TMP/ed_mf.tsv" 2>"$TMP/ed_mf.log"
check_eq "--min-match-frac=0.99: reads below 149/150 FILTERED (m); D3 (deletion, 150 '=') kept" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/ed_mf.tsv")" "S2/m I3/m OR5/m OR20/m OL5/m OL20/m "
check_eq "--min-match-frac=0.99: PS4G 15 -> 9 events" "$(awk '/^#TotalUniqueCounts:/{print $2}' "$TMP/ed_mf.ps4g")" "9"
if grep -q 'FILTERED reads (edit mode): 6 by match_frac' "$TMP/ed_mf.log"; then pass; else fail "--min-match-frac: FILTERED summary not logged"; fi
"$RB" $ERM --paired --err-stats --min-match-frac=0.99 "$PIDX" "$ED/r1.fa" "$ED/r2.fa" > "$TMP/ed_pe.tsv" 2>/dev/null
check_eq "--paired --min-match-frac=0.99 is per pair (sum '=' / 300): M3 (297) kept, C5 (295) FILTERED, both mates" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/ed_pe.tsv")" "C5/1/m C5/2/m "
"$RB" $ERM --paired --err-stats --min-match-frac=0.995 "$PIDX" "$ED/r1.fa" "$ED/r2.fa" > "$TMP/ed_pe2.tsv" 2>/dev/null
check_eq "--paired --min-match-frac=0.995: M2 (298/300), M3, C5 FILTERED" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s ", $1}' "$TMP/ed_pe2.tsv")" "M2/1 M2/2 M3/1 M3/2 C5/1 C5/2 "
"$RB" $ERM --paired --err-stats --err-clip-reject "$PIDX" "$ED/r1.fa" "$ED/r2.fa" > "$TMP/ed_pec.tsv" 2>/dev/null
check_eq "--paired --err-clip-reject: one overhanging mate rejects the pair (C, both mates)" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s/%s ", $1, $14}' "$TMP/ed_pec.tsv")" "C5/1/C C5/2/C "
"$RB" $ERM --paired --err-noclip --err-max-events=2 "$PIDX" "$ED/r1.fa" "$ED/r2.fa" > "$TMP/ed_pek.tsv" 2>/dev/null
check_eq "--paired --err-noclip --err-max-events=2: pair edits 0/2/3/5 -> M3 and C5 FILTERED" \
	"$(awk -F'\t' '$3=="FILTERED"{printf "%s ", $1}' "$TMP/ed_pek.tsv")" "M3/1 M3/2 C5/1 C5/2 "
"$RB" $ERM --paired --err-noclip --err-hist="$TMP/ed.hist" "$PIDX" "$ED/r1.fa" "$ED/r2.fa" > /dev/null 2>&1
check_eq "edit-mode --err-hist: pair edits 0/2/3/5 and pair match_frac bins 100/99/99/98" \
	"$(awk -F'\t' '$1=="pair" && $3>0{printf "%s ", $2} $1=="pair_mf" && $3>0{printf "%s:%s ", $2, $3}' "$TMP/ed.hist")" "0 2 3 5 100:1 99:2 98:1 "
"$RB" $ERM --err-noclip --trim-polya=10 "$PIDX" "$ED/se.fa" > /dev/null 2>"$TMP/ed_e1.log"
check_eq "edit mode + --trim-polya is an error (trimmed ends would be free)" "$?$(grep -c 'drop --trim-polya' "$TMP/ed_e1.log")" "11"
"$RB" $ERM --min-match-frac=1.5 "$PIDX" "$ED/se.fa" > /dev/null 2>"$TMP/ed_e2.log"
check_eq "--min-match-frac outside [0,1] is an error" "$?" "1"
if command -v valgrind >/dev/null 2>&1; then
	valgrind --error-exitcode=99 --leak-check=full -q "$RB" $ERM --paired --err-stats --err-cigar --min-match-frac=0.9 --err-hist="$TMP/ed_vg.hist" \
		"$PIDX" "$ED/r1.fa" "$ED/r2.fa" > /dev/null 2>"$TMP/ed_vg.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind (edit mode) reported errors or leaks; see $TMP/ed_vg.log"; fi
fi

# --- 17. refmap --ed-stats / --ed-hist: best edit distance to each assembly ---
# Same fixtures: the err reads come from a region every genome carries unchanged, so each
# assembly's value is the read's known edit count; P1/1 is Mo17+Ki3-only sequence, P1/2 sits on
# three Ki3 SNPs, P3/2 is junk.
EDM="refmap --ref-prefix=B73 --lift=$PLIFT -t2"
"$RB" $EDM --ed-stats="$TMP/ed_se.tsv" --ed-hist="$TMP/ed_se.hist" "$PIDX" "$ERR/se.fa" > "$TMP/ed_se.out" 2>"$TMP/ed_se.log"
check_eq "--ed-stats exits 0" "$?" "0"
"$RB" $EDM "$PIDX" "$ERR/se.fa" > "$TMP/ed_off.out" 2>/dev/null
check_eq "--ed-stats: refmap stdout unchanged" "$(cmp -s "$TMP/ed_se.out" "$TMP/ed_off.out" && echo same)" "same"
check_eq "--ed-stats header: assemblies in gamete order" "$(grep '^read' "$TMP/ed_se.tsv" | cut -f8-)" "$(printf 'B73\tKi3\tMo17\tOh43')"
check_eq "--ed-stats: every assembly at the known edit count (subs, 1-bp indels, end subs)" \
	"$(awk -F'\t' '!/^#/ && $1!="read"{printf "%s=%s:%s,%s,%s,%s ", $1, $3, $8, $9, $10, $11}' "$TMP/ed_se.tsv")" \
	"E0=0:0,0,0,0 E1=1:1,1,1,1 E2=2:2,2,2,2 E3=3:3,3,3,3 I1=1:1,1,1,1 D1=1:1,1,1,1 L1=1:1,1,1,1 R1=1:1,1,1,1 "
check_eq "--ed-stats: four assemblies at best, no distinct wrong copy, no flags" \
	"$(awk -F'\t' '!/^#/ && $1!="read"{print $4"/"$5"/"$6}' "$TMP/ed_se.tsv" | sort -u)" "4/NA/."
check_eq "--ed-hist: best 0/1/2/3 = 1/5/1/1 reads; per assembly x4" \
	"$(awk -F'\t' '$1=="read" && $2=="best" && $3<=3{printf "%s ", $4} $1=="read" && $2=="asm" && $3<=3{printf "%s ", $4}' "$TMP/ed_se.hist")" "1 5 1 1 4 20 4 4 "
check_eq "--ed-hist: sequencing-error fit on the best (one #unit line)" "$(grep -c '^#unit=read' "$TMP/ed_se.hist")" "1"
"$RB" $EDM --ed-max=2 --ed-stats="$TMP/ed_c2.tsv" "$PIDX" "$ERR/se.fa" > /dev/null 2>&1
check_eq "--ed-max=2: E3 (3 edits) is NA everywhere, E2 still 2" \
	"$(awk -F'\t' '$1=="E3"||$1=="E2"{printf "%s=%s:%s,%s ", $1, $3, $8, $11}' "$TMP/ed_c2.tsv")" "E2=2:2,2 E3=NA:NA,NA "
"$RB" $EDM --ed-stats="$TMP/ed_se.npy" "$PIDX" "$ERR/se.fa" > /dev/null 2>&1
check_eq "--ed-stats .npy: uint8, 8 reads x (4 assemblies + best + flags)" \
	"$(head -c 128 "$TMP/ed_se.npy" | tr -d '\0' | grep -ao "'descr': '|u1', 'fortran_order': False, 'shape': (8, 6)")" "'descr': '|u1', 'fortran_order': False, 'shape': (8, 6)"
check_eq "--ed-stats .npy: E3 row = 3 3 3 3, best 3" "$(od -An -tu1 -j $((128 + 3 * 6)) -N 5 "$TMP/ed_se.npy" | tr -s ' ')" " 3 3 3 3 3"
check_eq "--ed-stats .npy: column sidecar" "$(cut -f2 "$TMP/ed_se.npy.cols.tsv" | tr '\n' ' ')" "B73 Ki3 Mo17 Oh43 best flags "
"$RB" $EDM --paired --ed-stats="$TMP/ed_pe.tsv" --ed-hist="$TMP/ed_pe.hist" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/ed_pe.out" 2>/dev/null
check_eq "--paired --ed-stats: 94 mate rows + 47 pair rows" "$(awk -F'\t' '!/^#/ && $1!="read"{n[$2]++} END{print n[1]+0, n[2]+0, n["P"]+0}' "$TMP/ed_pe.tsv")" "47 47 47"
ed_row() { awk -F'\t' -v n="$1" -v m="$2" '$1==n && $2==m{print $8","$9","$10","$11}' "$TMP/ed_pe.tsv"; }
check_eq "P1/1: Mo17+Ki3 insertion sequence, NA elsewhere" "$(ed_row P1/1 1)" "NA,0,0,NA"
check_eq "P1/2: three Ki3 SNPs" "$(ed_row P1/2 2)" "0,3,0,0"
check_eq "P1 pair: per-assembly sum, NA if a mate is NA" "$(ed_row P1 P)" "NA,3,0,NA"
check_eq "P3/2 junk: no copy anywhere" "$(ed_row P3/2 2)/$(awk -F'\t' '$1=="P3/2"{print $3}' "$TMP/ed_pe.tsv")" "NA,NA,NA,NA/NA"
check_eq "--paired --ed-hist: 94 reads and 47 pairs" "$(grep -o '^#unit=[a-z]*	n=[0-9]*' "$TMP/ed_pe.hist" | tr '\n' ' ')" "#unit=read	n=94 #unit=pair	n=47 "
"$RB" $EDM --paired "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > "$TMP/ed_pe_off.out" 2>/dev/null
check_eq "--paired --ed-stats: refmap stdout unchanged" "$(cmp -s "$TMP/ed_pe.out" "$TMP/ed_pe_off.out" && echo same)" "same"
"$RB" $EDM --paired --ed-frac=0.5 --ed-stats="$TMP/ed_frac.tsv" --ed-hist="$TMP/ed_frac.hist" "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > /dev/null 2>&1
nfr=$(awk -F'\t' '!/^#/ && $2=="P"' "$TMP/ed_frac.tsv" | wc -l | tr -d ' ')
check_eq "--ed-frac=0.5: a subsample of whole pairs, the same in the histogram" \
	"$([ "$nfr" -gt 5 ] && [ "$nfr" -lt 42 ] && echo ok)/$(awk -F'\t' '!/^#/ && $2=="1"' "$TMP/ed_frac.tsv" | wc -l | tr -d ' ')/$(grep -o '^#unit=pair	n=[0-9]*' "$TMP/ed_frac.hist" | cut -d= -f3)" "ok/$nfr/$nfr"
check_eq "--ed-frac: sampled rows equal the full run's" \
	"$(grep -v '^#' "$TMP/ed_frac.tsv" | grep -vxFf <(grep -v '^#' "$TMP/ed_pe.tsv") | wc -l | tr -d ' ')" "0"
"$RB" chain --ref-prefix=B73 --ed-stats="$TMP/x.tsv" "$PIDX" "$ERR/se.fa" > /dev/null 2>"$TMP/ed_e1.log"
check_eq "--ed-stats on chain is an error" "$?$(grep -c 'apply to refmap only' "$TMP/ed_e1.log")" "11"
"$RB" $EDM --ed-hist="$TMP/x.hist" --ed-max=61 "$PIDX" "$ERR/se.fa" > /dev/null 2>"$TMP/ed_e2.log"
check_eq "--ed-max above 60 is an error" "$?$(grep -c 'ed-max must be' "$TMP/ed_e2.log")" "11"
"$RB" $EDM --ed-hist="$TMP/x.hist" --ed-frac=0 "$PIDX" "$ERR/se.fa" > /dev/null 2>"$TMP/ed_e3.log"
check_eq "--ed-frac=0 is an error" "$?" "1"

# --- 18. refmap read filters (preset E/F) and the full recommended (GRITS) flag set ---
RFM="refmap --ref-prefix=B73 --lift=$PLIFT -t2"
PROMF="--max-occ=-1 -l 19 --lift-local-win=20000 --lift-chain-nb=3 --lift-chain-interp --placed-min-chr-agree=1 --exact-min-asm-agree=1 --exact-max-ref-hits=1 --placed-max-spread=1000000 --min-core-len=100 --err-noclip --err-max-events=1"
"$RB" $RFM "$PIDX" "$PE/r1.fa" > "$TMP/rf_off.tsv" 2>/dev/null
"$RB" $RFM --placed-min-chr-agree=0 --exact-min-asm-agree=0 --exact-max-ref-hits=0 --placed-max-spread=0 --min-core-len=0 \
	"$PIDX" "$PE/r1.fa" > "$TMP/rf_zero.tsv" 2>/dev/null
check_eq "read filters set to 0 = off: byte-identical to no flags" "$(cmp -s "$TMP/rf_off.tsv" "$TMP/rf_zero.tsv" && echo same)" "same"
check_eq "--filter-stats appends 8 columns" "$("$RB" $RFM --filter-stats "$PIDX" "$PE/r1.fa" 2>/dev/null | awk -F'\t' '{print NF}' | sort -u)" \
	"$(( $(awk -F'\t' '{print NF}' "$TMP/rf_off.tsv" | sort -u) + 8 ))"
"$RB" $RFM --min-core-len=101 --filter-stats --ps4g="$TMP/rf_core.ps4g" "$PIDX" "$PE/r1.fa" > "$TMP/rf_core.tsv" 2>/dev/null
check_eq "--min-core-len above the 100 bp reads: every EXACT read FILTERED with reason l" \
	"$(awk -F'\t' '$2==100 && $3=="EXACT"' "$TMP/rf_core.tsv" | wc -l | tr -d ' ')/$(awk -F'\t' '$3=="FILTERED" && $NF=="l"' "$TMP/rf_core.tsv" | wc -l | tr -d ' ')" \
	"0/$(awk -F'\t' '$2==100 && $3=="EXACT"' "$TMP/rf_off.tsv" | wc -l | tr -d ' ')"
check_eq "FILTERED reads add nothing to --ps4g" "$(grep -v '^#' "$TMP/rf_core.ps4g" | awk 'NR>1{s+=$NF} END{print s+0}')" \
	"$(awk -F'\t' '$3=="PLACED"' "$TMP/rf_core.tsv" | wc -l | tr -d ' ')"
"$RB" $RFM $PROMF --filter-stats --err-stats --ps4g="$TMP/rf_prom.ps4g" --npy="$TMP/rf_prom.npy" --anchor-dist-npy \
	"$PIDX" "$PE/r1.fa" > "$TMP/rf_prom.tsv" 2>"$TMP/rf_prom.log"
check_eq "recommended GRITS flag set exits 0" "$?" "0"
"$RB" $RFM --max-occ=-1 -l 19 "$PIDX" "$PE/r1.fa" > "$TMP/rf_base.tsv" 2>/dev/null
check_eq "recommended flag set: the clean fixture loses no EXACT/PLACED read (vs the same --max-occ/-l, no filters)" \
	"$(awk -F'\t' '$3=="EXACT"||$3=="PLACED"' "$TMP/rf_prom.tsv" | wc -l | tr -d ' ')" \
	"$(awk -F'\t' '$3=="EXACT"||$3=="PLACED"' "$TMP/rf_base.tsv" | wc -l | tr -d ' ')"

# --- 19. refmap locate paths: the same output on every path; sorted hits (default); --original-hit-order; --filter-early ---
# --original-hit-order locates the reads of a chunk together (joint walk + replay of rb3_ssa_multi's order,
# rb3_ssa_multi_batch_joint); RB3_LOCATE_REPLAY=0 runs rb3_ssa_multi's own walk in turns
# (rb3_ssa_multi_batch); RB3_NO_BATCH=1 locates read by read with rb3_ssa_multi. All three must give
# byte-identical TSV, npy (+ sidecars) and PS4G body, for any thread count (the tests below marked
# "original order"); the default (sorted hits) is checked the same way further down.
ORIG="--original-hit-order"
LOC="refmap --ref-prefix=B73 --lift=$PLIFT $PROMF --filter-stats --err-stats --anchor-dist-npy"
loc_run() { # loc_run <tag> <env assignment or -> <refmap args...>
	local tag=$1 ev=$2; shift 2
	if [ "$ev" = "-" ]; then "$RB" $LOC --ps4g="$TMP/loc_$tag.ps4g" --npy="$TMP/loc_$tag.npy" "$@" > "$TMP/loc_$tag.tsv" 2>"$TMP/loc_$tag.log"
	else env "$ev" "$RB" $LOC --ps4g="$TMP/loc_$tag.ps4g" --npy="$TMP/loc_$tag.npy" "$@" > "$TMP/loc_$tag.tsv" 2>"$TMP/loc_$tag.log"; fi
}
loc_same() { # loc_same <tagA> <tagB>: every output byte-identical (PS4G without its #Command line)
	local a=$1 b=$2 f
	for f in tsv npy npy.bins.tsv npy.gametes.tsv npy.layout.tsv; do cmp -s "$TMP/loc_$a.$f" "$TMP/loc_$b.$f" || { echo "$f differs"; return; }; done
	diff <(grep -v '^#Command' "$TMP/loc_$a.ps4g") <(grep -v '^#Command' "$TMP/loc_$b.ps4g") >/dev/null || { echo "ps4g differs"; return; }
	echo same
}
cat "$PE/r1.fa" "$PE/r2.fa" > "$TMP/loc_reads.fa"
loc_run def - $ORIG -t2 "$PIDX" "$TMP/loc_reads.fa"; check_eq "locate: original order run exits 0" "$?" "0"
loc_run perread RB3_NO_BATCH=1 $ORIG -t2 "$PIDX" "$TMP/loc_reads.fa"
loc_run walk RB3_LOCATE_REPLAY=0 $ORIG -t2 "$PIDX" "$TMP/loc_reads.fa"
loc_run chk RB3_LOCATE_CHECK=1 $ORIG -t2 "$PIDX" "$TMP/loc_reads.fa"; check_eq "locate: RB3_LOCATE_CHECK=1 (replay == rb3_ssa_multi for every read) exits 0" "$?" "0"
# reads without an end-to-end match take the longest-SMEM fallback: put 1-3 substitutions into most reads
awk '/^>/{print; n++; next} {s=$0; if (n%4) {m=n%3+1; for(k=1;k<=m;k++){p=int(length(s)*k/(m+1))+n%7; b=substr(s,p,1); c=(b=="A")?"C":(b=="C")?"G":(b=="G")?"T":"A"; s=substr(s,1,p-1) c substr(s,p+1)}} print s}' "$TMP/loc_reads.fa" > "$TMP/loc_mut.fa"
loc_run mut - $ORIG -t2 "$PIDX" "$TMP/loc_mut.fa"
loc_run mutchk "RB3_SMEM_CHECK=1" $ORIG -t2 "$PIDX" "$TMP/loc_mut.fa"
check_eq "SMEM fallback: RB3_SMEM_CHECK=1 (longest SMEM == longest from rb3_fmd_smem_TG) exits 0, same output" "$?/$(loc_same mut mutchk)" "0/same"
check_eq "SMEM fallback: most mutated reads have no end-to-end match" "$(awk -F'\t' '$3!="UNPLACED" && $3!="MULTI" && $(NF-7) < $2' "$TMP/loc_mut.tsv" | wc -l | awk '{print ($1>30)}')" "1"
loc_run mutpr RB3_NO_BATCH=1 $ORIG -t2 "$PIDX" "$TMP/loc_mut.fa"
check_eq "locate, original order: mutated reads, chunked == read-by-read" "$(loc_same mut mutpr)" "same"
loc_run t1 - $ORIG -t1 "$PIDX" "$TMP/loc_reads.fa"
loc_run t5 - $ORIG -t5 -K 3000 "$PIDX" "$TMP/loc_reads.fa"
check_eq "locate, original order: == read-by-read rb3_ssa_multi (RB3_NO_BATCH=1)" "$(loc_same def perread)" "same"
check_eq "locate, original order: == rb3_ssa_multi's walk in turns (RB3_LOCATE_REPLAY=0)" "$(loc_same def walk)" "same"
check_eq "locate, original order: identical for -t1, -t2, -t5 -K 3000" "$(loc_same def t1)/$(loc_same def t5)" "same/same"
if [ -n "${SIM:-}" ] && [ -s "$SIM/p.fmd.ssa" ]; then # many copies, SA sampled 1/16: long joint walks
	"$RB" extract -f "$SIM/ref_queries.tsv" "$SIM/p.fmd" > "$TMP/loc_sim.fa" 2>/dev/null
	cat "$SIM/direct.fa" "$TMP/loc_sim.fa" > "$TMP/loc_sim_all.fa"
	env RB3_LOCATE_CHECK=1 RB3_SMEM_CHECK=1 "$RB" refmap $ORIG --ref-prefix=B73 --lift="$SIM/p.lift" --max-occ=-1 -l 19 -t2 "$SIM/p.fmd" "$TMP/loc_sim_all.fa" > "$TMP/loc_simchk.tsv" 2>"$TMP/loc_simchk.log"
	check_eq "locate: RB3_LOCATE_CHECK=1 on the simulated pangenome exits 0" "$?" "0"
	env RB3_NO_BATCH=1 "$RB" refmap $ORIG --ref-prefix=B73 --lift="$SIM/p.lift" --max-occ=-1 -l 19 -t2 "$SIM/p.fmd" "$TMP/loc_sim_all.fa" > "$TMP/loc_simpr.tsv" 2>/dev/null
	check_eq "locate, original order: simulated pangenome, chunked == read-by-read" "$(cmp -s "$TMP/loc_simchk.tsv" "$TMP/loc_simpr.tsv" && echo same)" "same"
fi

# identical reads are placed once per batch and the result copied (in input order): the same output
# as placing every read (RB3_NO_DEDUP=1), single-end, --sorted-hits and --paired (duplicated pairs)
awk '/^>/{n++; print $0 "_c" n; next} {print}' "$TMP/loc_reads.fa" "$TMP/loc_mut.fa" "$TMP/loc_reads.fa" "$TMP/loc_mut.fa" > "$TMP/loc_dup.fa"
loc_run dup - -t3 $ORIG "$PIDX" "$TMP/loc_dup.fa"
loc_run dupoff RB3_NO_DEDUP=1 -t3 $ORIG "$PIDX" "$TMP/loc_dup.fa"
check_eq "dedup, original order: identical reads placed once, output == every read placed" "$(loc_same dup dupoff)" "same"
check_eq "dedup: the log reports the distinct sequences" "$(grep -c 'placed [0-9]* distinct sequences for 376 reads' "$TMP/loc_dup.log")" "1"
loc_run dups - -t3 "$PIDX" "$TMP/loc_dup.fa"
loc_run dupsoff RB3_NO_DEDUP=1 -t3 "$PIDX" "$TMP/loc_dup.fa"
check_eq "dedup, default (sorted hits): output == every read placed" "$(loc_same dups dupsoff)" "same"
for k in 1 2; do awk -v k=$k '/^>/{n++; sub(/\/[12]$/, ""); print $0 "_d" int((n-1)/47) "/" k; next} {print}' "$PE/r$k.fa" "$PE/r$k.fa" "$PE/r$k.fa" > "$TMP/loc_dup_r$k.fa"; done
loc_run duppe - -t3 --paired "$PIDX" "$TMP/loc_dup_r1.fa" "$TMP/loc_dup_r2.fa"; check_eq "dedup: --paired with duplicated pairs exits 0" "$?" "0"
loc_run duppeoff RB3_NO_DEDUP=1 -t3 --paired "$PIDX" "$TMP/loc_dup_r1.fa" "$TMP/loc_dup_r2.fa"
check_eq "dedup: --paired, output == every read placed" "$(loc_same duppe duppeoff)" "same"

# Default (sorted hits): joint copy walking with hits in (sequence, position) order. The hits of a read are
# the same SET as with --original-hit-order; only their order differs, and refmap breaks ties by order
# (first reference copy of an EXACT read, the copy kept per assembly sequence, the order of the carrier
# list). So, per read: same carrier SET; and the output does not depend on the SA sampling rate
# (checked byte-for-byte across `ssa -s`). --sorted-hits (old option) = the default.
loc_run sorted - -t2 "$PIDX" "$TMP/loc_reads.fa"; check_eq "default (sorted hits) exits 0" "$?" "0"
loc_run sorted_opt - -t2 --sorted-hits "$PIDX" "$TMP/loc_reads.fa"
check_eq "--sorted-hits is the default" "$(loc_same sorted sorted_opt)" "same"
check_eq "sorted hits: same reads in the same order as the original order" "$(cut -f1 "$TMP/loc_sorted.tsv" | md5sum)" "$(cut -f1 "$TMP/loc_def.tsv" | md5sum)"
srt_carriers() { awk -F'\t' '{n=split($5,a,","); for(i=1;i<=n;i++){sub(/:.*/,"",a[i])}; asort(a); s=""; for(i=1;i<=n;i++) s=s a[i] ","; print $1"\t"$4"\t"s}' "$1"; }
check_eq "sorted hits vs original order: per read the same number and set of carrier sequences" \
	"$(diff <(srt_carriers "$TMP/loc_sorted.tsv") <(srt_carriers "$TMP/loc_def.tsv") >/dev/null && echo same)" "same"
cp "$PIDX" "$TMP/pe_ss1.fmd"; cp "$PIDX.len.gz" "$TMP/pe_ss1.fmd.len.gz"
"$RB" ssa -s1 -o "$TMP/pe_ss1.fmd.ssa" "$TMP/pe_ss1.fmd" >/dev/null 2>&1
loc_run sorted_ss1 - -t2 "$TMP/pe_ss1.fmd" "$TMP/loc_reads.fa"
check_eq "sorted hits: output identical across SA sampling rates (ssa -s8 / -s1)" "$(loc_same sorted sorted_ss1)" "same"
loc_run sorted_t1 - -t1 "$PIDX" "$TMP/loc_reads.fa"
loc_run sorted_t5 - -t5 -K 3000 "$PIDX" "$TMP/loc_reads.fa"
check_eq "sorted hits: identical for -t1, -t2, -t5 -K 3000" "$(loc_same sorted sorted_t1)/$(loc_same sorted sorted_t5)" "same/same"
env RB3_NO_BATCH=1 "$RB" $LOC -t2 "$PIDX" "$TMP/loc_reads.fa" > "$TMP/loc_sorted_pr.tsv" 2>/dev/null
check_eq "sorted hits: chunked == read-by-read" "$(cmp -s "$TMP/loc_sorted.tsv" "$TMP/loc_sorted_pr.tsv" && echo same)" "same"
loc_run sorted_mut - -t2 "$PIDX" "$TMP/loc_mut.fa"
env RB3_NO_BATCH=1 "$RB" $LOC -t2 "$PIDX" "$TMP/loc_mut.fa" > "$TMP/loc_sorted_mutpr.tsv" 2>/dev/null
check_eq "sorted hits: mutated reads, chunked == read-by-read" "$(cmp -s "$TMP/loc_sorted_mut.tsv" "$TMP/loc_sorted_mutpr.tsv" && echo same)" "same"
# --original-hit-order reproduces develop: the original golden lines of sections 1 and 11
"$RB" refmap --ref-prefix=B73 --walk --original-hit-order -t1 "$IDX" "$DIR/queries.fa" > "$TMP/orig_baseline.tsv" 2>/dev/null
check_line_in "--original-hit-order: ins_query carriers in develop's order" "$TMP/orig_baseline.tsv" \
	"$(printf 'ins_query\t150\tPLACED\t6\tOh43_chr1:+,B97_chr1:+,CML247_chr1:+,Mo17_chr1:+,Ki3_chr1:+,Tx303_chr1:+\tB73_chr1\t+\t300\t300\t0\t500')"
"$RB" refmap --ref-prefix=B73 --lift="$PLIFT" -t2 --paired --original-hit-order "$PIDX" "$PE/r1.fa" "$PE/r2.fa" > /dev/null 2>"$TMP/orig_pe.log"
check_eq "--original-hit-order --paired: develop's insert-size estimate (41 pairs, mean 399.5; P6 rescued)" \
	"$(grep -c 'insert size from 41 pairs: mean 399.5' "$TMP/orig_pe.log")" "1"

# --filter-early (single-end): --min-core-len / --err-max-events applied before locating. npy and
# PS4G are byte-identical to the run without it; TSV rows differ only for reads rejected early: they
# are FILTERED with reason l or e and no hit list, where the late filter made them FILTERED (same
# reason) or, when no projection held, UNPLACED.
loc_run early - -t2 $ORIG --filter-early "$PIDX" "$TMP/loc_reads.fa"; check_eq "--filter-early exits 0" "$?" "0"
check_eq "--filter-early: npy, sidecars and PS4G identical to the late filters" \
	"$(for f in npy npy.bins.tsv npy.gametes.tsv npy.layout.tsv; do cmp -s "$TMP/loc_def.$f" "$TMP/loc_early.$f" || echo "$f"; done; diff <(grep -v '^#Command' "$TMP/loc_def.ps4g") <(grep -v '^#Command' "$TMP/loc_early.ps4g") >/dev/null || echo ps4g)" ""
check_eq "--filter-early: every differing TSV row is an early FILTERED l/e that was FILTERED (same reason) or UNPLACED" \
	"$(paste -d '|' "$TMP/loc_def.tsv" "$TMP/loc_early.tsv" | awk -F'|' '$1 != $2 { na=split($1,a,"\t"); nb=split($2,b,"\t");
		if (!(b[3]=="FILTERED" && (b[nb]=="l" || b[nb]=="e") && (a[3]=="UNPLACED" || (a[3]=="FILTERED" && a[na]==b[nb])))) bad++ } END{print bad+0}')" "0"
# --no-tsv: nothing on stdout, npy/PS4G identical to the default (it implies --filter-early)
loc_run notsv - -t2 $ORIG --no-tsv "$PIDX" "$TMP/loc_mut.fa"
loc_run notsv_s - -t2 --no-tsv "$PIDX" "$TMP/loc_mut.fa"
check_eq "--no-tsv (default sorted hits): npy, sidecars and PS4G identical to the default" \
	"$(for f in npy npy.bins.tsv npy.gametes.tsv npy.layout.tsv; do cmp -s "$TMP/loc_sorted_mut.$f" "$TMP/loc_notsv_s.$f" || echo "$f"; done; diff <(grep -v '^#Command' "$TMP/loc_sorted_mut.ps4g") <(grep -v '^#Command' "$TMP/loc_notsv_s.ps4g") >/dev/null || echo ps4g)" ""
check_eq "--no-tsv: empty stdout, npy, sidecars and PS4G identical to the default" \
	"$(wc -c < "$TMP/loc_notsv.tsv" | tr -d ' ')/$(for f in npy npy.bins.tsv npy.gametes.tsv npy.layout.tsv; do cmp -s "$TMP/loc_mut.$f" "$TMP/loc_notsv.$f" || echo "$f"; done; diff <(grep -v '^#Command' "$TMP/loc_mut.ps4g") <(grep -v '^#Command' "$TMP/loc_notsv.ps4g") >/dev/null || echo ps4g)" "0/"
"$RB" $LOC $ORIG --min-core-len=101 --filter-early --ps4g="$TMP/loc_early101.ps4g" -t2 "$PIDX" "$TMP/loc_reads.fa" > "$TMP/loc_early101.tsv" 2>/dev/null
"$RB" $LOC $ORIG --min-core-len=101 --ps4g="$TMP/loc_late101.ps4g" -t2 "$PIDX" "$TMP/loc_reads.fa" > "$TMP/loc_late101.tsv" 2>/dev/null
check_eq "--filter-early: 88 reads rejected early at --min-core-len=101" "$(awk -F'\t' '$3=="FILTERED" && $NF=="l"' "$TMP/loc_early101.tsv" | wc -l | tr -d ' ')" "88"
check_eq "--filter-early, --min-core-len=101: PS4G identical, every 100 bp read FILTERED (l), MULTI or UNPLACED" \
	"$(diff <(grep -v '^#Command' "$TMP/loc_early101.ps4g") <(grep -v '^#Command' "$TMP/loc_late101.ps4g") >/dev/null && echo same)/$(awk -F'\t' '$2==100 && $3!="UNPLACED" && $3!="MULTI" && !($3=="FILTERED" && $NF=="l")' "$TMP/loc_early101.tsv" | wc -l | tr -d ' ')" "same/0"

# the log line "rows by status" counts the table's status column, and is written with --no-tsv too
st_tab() { awk -F'\t' '{c[$3]++} END{printf "%d EXACT, %d PLACED, %d MULTI, %d FILTERED, %d UNPLACED, %d ONE_SIDE", c["EXACT"], c["PLACED"], c["MULTI"], c["FILTERED"], c["UNPLACED"], c["ONE_SIDE"]}' "$1"; }
st_log() { sed -n 's/.*rows by status: //p' "$1"; }
"$RB" $LOC -t2 "$PIDX" "$TMP/loc_mut.fa" > "$TMP/st_def.tsv" 2> "$TMP/st_def.log"
check_eq "rows-by-status log line == status column of the table" "$(st_log "$TMP/st_def.log")" "$(st_tab "$TMP/st_def.tsv")"
"$RB" $LOC -t2 --filter-early "$PIDX" "$TMP/loc_mut.fa" > "$TMP/st_early.tsv" 2>/dev/null
"$RB" $LOC -t2 --no-tsv "$PIDX" "$TMP/loc_mut.fa" > /dev/null 2> "$TMP/st_notsv.log"
check_eq "--no-tsv: the log counts the statuses the --filter-early table has" "$(st_log "$TMP/st_notsv.log")" "$(st_tab "$TMP/st_early.tsv")"

# --- memory safety, if valgrind is available ---
if command -v valgrind >/dev/null 2>&1; then
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --walk --ps4g "$TMP/vg.ps4g" --npy "$TMP/vg.npy" --label-bed "$TMP/labels.bed" -t1 "$IDX" "$DIR/queries.fa" \
		> /dev/null 2>"$TMP/valgrind.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks; see $TMP/valgrind.log"; cat "$TMP/valgrind.log" >&2; fi

	# --target-hits with real multi-threaded compute (-t4), exercising the
	# atomic hit counter under actual concurrent access.
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --walk --target-hits=5 -K 10 -t4 "$IDX" "$TMP/target_hits.fa" \
		> /dev/null 2>"$TMP/valgrind_target.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on --target-hits; see $TMP/valgrind_target.log"; cat "$TMP/valgrind_target.log" >&2; fi

	# chain --support=best with --lift and the npy accumulator (best-support masks, lift projections)
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" chain --ref-prefix=B73 -l 19 --lift="$TMP/sup.lift" --support=best --npy "$TMP/vg_sup.npy" --anchor-dist-npy -t2 \
		"$TMP/sup.fmd" "$TMP/sup_q.fa" > /dev/null 2>"$TMP/valgrind_sup.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on chain --support=best; see $TMP/valgrind_sup.log"; cat "$TMP/valgrind_sup.log" >&2; fi

	# --paired: projections, rescue, pair events and the per-read file
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --lift="$TMP/pe.lift" --paired --ps4g "$TMP/vg_pe.ps4g" --npy "$TMP/vg_pe.npy" --ps4g-per-read "$TMP/vg_pe.pr" -K 2000 -t2 \
		"$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_pe.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on refmap --paired; see $TMP/valgrind_pe.log"; cat "$TMP/valgrind_pe.log" >&2; fi
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" chain --ref-prefix=B73 -l 19 --lift="$TMP/pe.lift" --paired --support=best --ps4g "$TMP/vg_ch.ps4g" -K 2000 -t2 \
		"$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_ch_pe.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on chain --paired"; cat "$TMP/valgrind_ch_pe.log" >&2; fi
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" sw --paired -p 64 -K 2000 -t2 "$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_sw_pe.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on sw --paired"; cat "$TMP/valgrind_sw_pe.log" >&2; fi
	for ml in 1 5000; do
		valgrind --error-exitcode=99 --leak-check=full -q \
			"$RB" refmap --ref-prefix=B73 --lift="$TMP/pe.lift" --paired --max-locate=$ml --ps4g "$TMP/vg_ml.ps4g" -t2 \
			"$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_ml$ml.log"
		if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on refmap --max-locate=$ml"; cat "$TMP/valgrind_ml$ml.log" >&2; fi
	done
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --lift="$TMP/pe.lift" --paired --err-max-events=auto --err-hist="$TMP/vg_err.hist" --err-stats \
		--max-ref-span=5000 --pe-drop-disc --ps4g "$TMP/vg_err.ps4g" -K 2000 -t2 "$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_err.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on refmap --err-*"; cat "$TMP/valgrind_err.log" >&2; fi
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" mem --paired -p 64 -K 2000 -t2 "$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_mem_pe.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on mem --paired; see $TMP/valgrind_mem_pe.log"; cat "$TMP/valgrind_mem_pe.log" >&2; fi
	# extract: multi-threaded direct extraction, and --lift projection incl. failures
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" extract -t2 -f "$TMP/rand.tsv" "$IDX" > /dev/null 2>"$TMP/valgrind_extract.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on extract; see $TMP/valgrind_extract.log"; fi
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" extract --lift="$TMP/inv.lift" --lift-k 31 --ref-prefix=B73 -f "$TMP/inv_q.tsv" "$TMP/inv.fmd" > /dev/null 2>"$TMP/valgrind_extract_lift.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on extract --lift; see $TMP/valgrind_extract_lift.log"; fi
	if [ -s "$TMP/sim/p.lift" ]; then # snapping incl. the wide retry and walk-inward paths
		valgrind --error-exitcode=99 --leak-check=full -q \
			"$RB" extract --lift="$TMP/sim/p.lift" --ref-prefix=B73 -t2 -f "$TMP/sim/ref_queries.tsv" "$TMP/sim/p.fmd" > /dev/null 2>"$TMP/valgrind_extract_snap.log"
		if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on extract snapping; see $TMP/valgrind_extract_snap.log"; fi
	fi
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --lift="$TMP/pe.lift" --paired --ed-stats="$TMP/vg_ed.npy" --ed-hist="$TMP/vg_ed.hist" --ed-tiles=6 \
		--ed-budget=50 --ed-max-loc=1 -K 2000 -t2 "$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_ed.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on refmap --ed-stats"; cat "$TMP/valgrind_ed.log" >&2; fi
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --lift="$TMP/pe.lift" --paired $PROMF --filter-stats --err-stats --err-cigar \
		--ed-stats="$TMP/vg_prom_ed.tsv" --ed-hist="$TMP/vg_prom_ed.hist" --ps4g "$TMP/vg_prom.ps4g" --npy "$TMP/vg_prom.npy" --anchor-dist-npy \
		-K 2000 -t2 "$TMP/pe.fmd" "$DIR/pe/r1.fa" "$DIR/pe/r2.fa" > /dev/null 2>"$TMP/valgrind_prom.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on the recommended flag set + --ed-stats"; cat "$TMP/valgrind_prom.log" >&2; fi
	valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --lift="$TMP/pe.lift" $PROMF --sorted-hits --filter-early --timing --ps4g "$TMP/vg_sorted.ps4g" --npy "$TMP/vg_sorted.npy" \
		-K 2000 -t2 "$TMP/pe.fmd" "$TMP/loc_reads.fa" > /dev/null 2>"$TMP/valgrind_sorted.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on refmap --sorted-hits --filter-early"; cat "$TMP/valgrind_sorted.log" >&2; fi
	RB3_LOCATE_CHECK=1 valgrind --error-exitcode=99 --leak-check=full -q \
		"$RB" refmap --ref-prefix=B73 --lift="$TMP/pe.lift" $PROMF --original-hit-order -K 2000 -t2 "$TMP/pe.fmd" "$TMP/loc_dup.fa" > /dev/null 2>"$TMP/valgrind_replay.log"
	if [ $? -eq 0 ]; then pass; else fail "valgrind reported errors or leaks on the default locate (replay, dedup) with RB3_LOCATE_CHECK=1"; cat "$TMP/valgrind_replay.log" >&2; fi
else
	echo "SKIP: valgrind not installed; skipping the memory-safety pass" >&2
fi

echo "run_integration: $n_pass passed, $n_fail failed"
[ "$n_fail" -eq 0 ]
