#!/bin/bash
# build_index.sh -- build a ropebwt3 pangenome index from one FASTA per assembly, resumably.
#
#   build_index.sh KEYFILE REF_NAME OUT_PREFIX [THREADS]
#
#   KEYFILE     two whitespace-separated columns per line: FASTA path (.fa or .fa.gz), assembly name.
#               The reference must be the FIRST line. Names may not contain '_'. '#' lines are skipped.
#   REF_NAME    the reference assembly's name (as in KEYFILE), e.g. B73
#   OUT_PREFIX  output prefix, e.g. /data/pangenome/maize25 -> maize25.fmd, maize25.fmd.ssa, ...
#   THREADS     threads for build / ssa / lift [8]
#
# Writes OUT_PREFIX.fmr (kept for adding assemblies later), .fmd, .fmd.ssa, .fmd.len.gz,
# .k50_s200.lift, and a work directory OUT_PREFIX.build/ (logs, per-step markers, the renamed reference FASTA).
# Steps: check every input first (names, ACGTN-only sequence, contig names), then add the assemblies to the
# index ONE AT A TIME in keyfile order, convert to .fmd, write .len.gz, build the sampled suffix array, build
# the lift, and run check_index.sh. Each finished step leaves a marker, so re-running the same command after
# a crash or a kill resumes where it stopped. Run only one build at a time per machine (memory).
#
# Environment (all optional):
#   ROPEBWT3       ropebwt3-phg binary [ropebwt3 on PATH]
#   SSA_RATE       ssa -s: one suffix-array sample per 2^SSA_RATE bases [8]
#   LIFT_K, LIFT_S lift anchor length and stride [50, 200]; NO_LIFT=1 skips the lift
#   KEEP_RENAMED=1 keep every renamed FASTA in OUT_PREFIX.build/renamed (default: only the reference's)
#   BASE_PREFIX    (used by add_assembly.sh) start from this existing index instead of an empty one
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/_common.sh"

[ $# -ge 3 ] && [ $# -le 4 ] || { sed -n '2,25p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
KEYFILE=$1; REF=$2; OUT=$3; T=${4:-8}
SSA_RATE=${SSA_RATE:-8}; LIFT_K=${LIFT_K:-50}; LIFT_S=${LIFT_S:-200}
BASE=${BASE_PREFIX:-}
[[ "$T" =~ ^[0-9]+$ ]] || die "THREADS must be a number, got '$T'"
find_rb3; need_cmds build ssa lift
check_name "$REF"

W="$OUT.build"
mkdir -p "$(dirname "$OUT")" "$W"/{precheck,len,steps,done,logs,renamed}

# ---------------------------------------------------------------- inputs
read_keyfile "$KEYFILE"
N=${#KEY_NAME[@]}
declare -A SEEN=()
EXISTING=()
if [ -n "$BASE" ]; then   # names already in the base index
  [ -s "$BASE.fmd.len.gz" ] || die "base index $BASE has no $BASE.fmd.len.gz"
  mapfile -t EXISTING < <(gzip -cd "$BASE.fmd.len.gz" | cut -f1 | sed 's/_.*//' | awk '!s[$0]++')
  for e in "${EXISTING[@]}"; do SEEN[$e]=base; done
  [ -n "${SEEN[$REF]:-}" ] || die "reference '$REF' is not in the base index $BASE (it has: ${EXISTING[*]})"
  [ "${NO_LIFT:-0}" = 1 ] || [ -n "${REF_FASTA:-}" ] || [ -s "$BASE.build/renamed/${REF}_renamed.fa" ] \
    || die "the new lift needs the reference FASTA: set REF_FASTA=/path/to/$REF.fa (or NO_LIFT=1 to skip the lift)"
fi
for i in "${!KEY_NAME[@]}"; do
  n=${KEY_NAME[$i]}; check_name "$n"
  [ -z "${SEEN[$n]:-}" ] || die "assembly '$n' appears twice (keyfile, or already in the base index). An index cannot hold the same name twice."
  SEEN[$n]=1
  [ -r "${KEY_FA[$i]}" ] || die "cannot read FASTA for $n: ${KEY_FA[$i]}"
done
if [ -z "$BASE" ]; then
  [ "${KEY_NAME[0]}" = "$REF" ] || die "the reference '$REF' must be the first line of $KEYFILE (first is '${KEY_NAME[0]}')"
fi
for n in "${!SEEN[@]}"; do
  [ "$n" = "$REF" ] && continue
  starts_with "$REF" "$n" && die "assembly '$n' starts with the reference name '$REF': --ref-prefix=$REF would treat its contigs as reference. Rename it."
done

# The keyfile must not change between a run and its resume (the index already holds the finished ones).
SNAP="$W/keyfile.tsv"
CUR=$(for i in "${!KEY_NAME[@]}"; do printf '%s\t%s\n' "${KEY_FA[$i]}" "${KEY_NAME[$i]}"; done; [ -n "$BASE" ] && printf '#base\t%s\n' "$BASE"; printf '#ref\t%s\n' "$REF")
if [ -f "$SNAP" ] && [ "$CUR" != "$(cat "$SNAP")" ] && ! ls "$W"/done/*.done > /dev/null 2>&1; then
  log "the keyfile changed before anything was built: checking the inputs again"
  rm -f "$W"/precheck/* "$W"/len/* "$W"/renamed/* "$SNAP"
fi
if [ -f "$SNAP" ]; then
  [ "$CUR" = "$(cat "$SNAP")" ] || die "$KEYFILE (or REF/BASE) differs from the one this build started with ($SNAP). To add assemblies to a finished index use add_assembly.sh; to start over, delete $W and the $OUT.* files."
  log "resuming the build in $W"
else
  echo "$CUR" > "$SNAP"
fi

# ---------------------------------------------------------------- 1. check every input before the long part
for i in "${!KEY_NAME[@]}"; do
  n=${KEY_NAME[$i]}
  [ -f "$W/precheck/$n.ok" ] && continue
  log "checking $n (${KEY_FA[$i]})"
  if ! precheck_fasta "${KEY_FA[$i]}" "$n" > "$W/precheck/$n.problems"; then
    cat "$W/precheck/$n.problems" >&2
    die "$n failed the input check (nothing has been built). Fix the FASTA (references/troubleshooting.md) and re-run."
  fi
  touch "$W/precheck/$n.ok"
done

# ---------------------------------------------------------------- 2. add the assemblies one at a time
step_fmr() { printf '%s/steps/%03d_%s.fmr' "$W" "$1" "$2"; }
PREV=""
[ -n "$BASE" ] && { if [ -s "$BASE.fmr" ]; then PREV="$BASE.fmr"; else PREV="$BASE.fmd"; fi; [ -s "$PREV" ] || die "base index $BASE has neither .fmr nor .fmd"; }
if [ -f "$W/done/all.done" ]; then
  log "all $N assemblies already in the index"
else
  for i in "${!KEY_NAME[@]}"; do
    n=${KEY_NAME[$i]}; cur=$(step_fmr "$i" "$n")
    if [ -f "$W/done/$n.done" ] || [ -s "$cur" ]; then   # the .fmr is moved into place only when complete
      touch "$W/done/$n.done"; PREV=$cur; continue
    fi
    ren="$W/renamed/${n}_renamed.fa"
    lenf="$W/len/$(printf %03d "$i")_$n.len"
    [ -s "$ren" ] && [ -s "$lenf" ] || rename_fasta "${KEY_FA[$i]}" "$n" "$ren" "$lenf"
    if [ -z "$PREV" ]; then
      timed "[$((i+1))/$N] index $n" "$W/logs/build_$n.log" "$RB3" build -t "$T" -bo "$cur.tmp" "$ren"
    else
      timed "[$((i+1))/$N] add $n" "$W/logs/build_$n.log" "$RB3" build -t "$T" -i "$PREV" -bo "$cur.tmp" "$ren"
    fi
    mv "$cur.tmp" "$cur"; touch "$W/done/$n.done"
    case "$PREV" in "$W"/steps/*) rm -f "$PREV";; esac      # keep only the newest step
    [ "$n" = "$REF" ] || [ "${KEEP_RENAMED:-0}" = 1 ] || rm -f "$ren"
    PREV=$cur
  done
  last=$(step_fmr $((N-1)) "${KEY_NAME[$((N-1))]}")
  mv "$last" "$OUT.fmr.tmp"; mv "$OUT.fmr.tmp" "$OUT.fmr"; touch "$W/done/all.done"
fi
rm -f "$W"/steps/*.fmr "$W"/steps/*.tmp 2>/dev/null || true

# ---------------------------------------------------------------- 3. static index, names, suffix array, lift
if [ ! -s "$OUT.fmd" ]; then
  timed "convert .fmr -> .fmd" "$W/logs/fmd.log" "$RB3" build -i "$OUT.fmr" -do "$OUT.fmd.tmp"
  mv "$OUT.fmd.tmp" "$OUT.fmd"
fi
if [ ! -s "$OUT.fmd.len.gz" ]; then
  { [ -n "$BASE" ] && gzip -cd "$BASE.fmd.len.gz"; cat "$W"/len/*.len; } | gzip > "$OUT.fmd.len.gz.tmp"
  mv "$OUT.fmd.len.gz.tmp" "$OUT.fmd.len.gz"
fi
if [ ! -s "$OUT.fmd.ssa" ]; then
  timed "sampled suffix array (ssa -s $SSA_RATE)" "$W/logs/ssa.log" "$RB3" ssa -t "$T" -s "$SSA_RATE" -o "$OUT.fmd.ssa.tmp" "$OUT.fmd"
  mv "$OUT.fmd.ssa.tmp" "$OUT.fmd.ssa"
fi
LIFT="$OUT.k${LIFT_K}_s${LIFT_S}.lift"
if [ "${NO_LIFT:-0}" != 1 ] && [ ! -s "$LIFT" ]; then
  REFFA="$W/renamed/${REF}_renamed.fa"
  if [ ! -s "$REFFA" ]; then      # extending an index: the reference FASTA comes from the base build or REF_FASTA
    if [ -n "${REF_FASTA:-}" ]; then
      precheck_fasta "$REF_FASTA" "$REF" >&2 || die "REF_FASTA=$REF_FASTA failed the input check"
      rename_fasta "$REF_FASTA" "$REF" "$REFFA" "$W/ref.len"
    elif [ -n "$BASE" ] && [ -s "$BASE.build/renamed/${REF}_renamed.fa" ]; then
      REFFA="$BASE.build/renamed/${REF}_renamed.fa"
    else
      die "the lift needs the reference FASTA: set REF_FASTA=/path/to/$REF.fa (or NO_LIFT=1 to skip the lift)"
    fi
  fi
  timed "lift -k $LIFT_K -s $LIFT_S" "$W/logs/lift.log" "$RB3" lift --ref-prefix="$REF" -k "$LIFT_K" -s "$LIFT_S" -t "$T" -o "$LIFT.tmp" "$OUT.fmd" "$REFFA"
  mv "$LIFT.tmp" "$LIFT"
fi

# ---------------------------------------------------------------- 4. sanity checks
L=""; [ "${NO_LIFT:-0}" != 1 ] && L=$LIFT
"$HERE/check_index.sh" "$OUT.fmd" "$REF" $L
log "finished: $OUT.fmd (+ .ssa, .len.gz)${L:+, $L}; the lift was built with -k $LIFT_K -s $LIFT_S (pass these to asmqc / extract --lift-k)"
