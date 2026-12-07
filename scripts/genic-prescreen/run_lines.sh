#!/usr/bin/env bash
# Run genic_prescreen.py (and, if AW_DIR is set, the AnchorWave validation eval_aw.py) for many lines in parallel.
#
# usage: run_lines.sh LINES_FILE OUT_DIR
#   LINES_FILE  one line name per row (gVCF basename without .g.vcf.gz)
# environment (all required unless marked optional):
#   ASMQC_DIR   directory with <line>.g.vcf.gz (+ .csi) from ropebwt3 asmqc-fa / asmqc-idx --gvcf
#   GFF         (optional) B73 GFF3; without it the screen and validation are genome-wide
#   CHAINS_DIR  (optional) directory with <line>.chains.tsv from the same asmqc run
#   AWSCORE     (optional) awscore_runs binary (enables the forced-alignment estimate)
#   AW_DIR      (optional) AnchorWave gVCF directory -> also run eval_aw.py
#   JOBS        parallel lines (default 8)        PYTHON (default python3)        BCFTOOLS (default bcftools)
#   EXTRA       extra genic_prescreen.py arguments (e.g. "--genic cds"); passed to eval_aw.py only via EVAL_EXTRA
set -euo pipefail
LINES=$1; OUT=$2
HERE=$(cd "$(dirname "$0")" && pwd)
: "${ASMQC_DIR:?}"
JOBS=${JOBS:-8}; PYTHON=${PYTHON:-python3}; BCFTOOLS=${BCFTOOLS:-bcftools}
mkdir -p "$OUT/logs"
export HERE OUT PYTHON BCFTOOLS ASMQC_DIR GFF=${GFF:-}
export CHAINS_DIR=${CHAINS_DIR:-} AWSCORE=${AWSCORE:-} AW_DIR=${AW_DIR:-} EXTRA=${EXTRA:-} EVAL_EXTRA=${EVAL_EXTRA:-}
one() {
  L=$1
  [ -s "$OUT/$L.done" ] && return 0
  args=(--gvcf "$ASMQC_DIR/$L.g.vcf.gz" --out-prefix "$OUT/$L" --bcftools "$BCFTOOLS")
  g=(); [ -n "$GFF" ] && g=(--gff "$GFF")
  [ -n "$CHAINS_DIR" ] && [ -s "$CHAINS_DIR/$L.chains.tsv" ] && args+=(--chains "$CHAINS_DIR/$L.chains.tsv")
  [ -n "$AWSCORE" ] && args+=(--awscore "$AWSCORE")
  /usr/bin/time -v "$PYTHON" "$HERE/genic_prescreen.py" "${args[@]}" "${g[@]}" $EXTRA > "$OUT/logs/$L.prescreen.log" 2>&1
  if [ -n "$AW_DIR" ]; then
    PYTHONPATH="$HERE" /usr/bin/time -v "$PYTHON" "$HERE/eval_aw.py" --aw-gvcf "$AW_DIR/$L.g.vcf.gz" --prescreen "$OUT/$L" \
      "${g[@]}" --out-prefix "$OUT/$L" --bcftools "$BCFTOOLS" $EVAL_EXTRA > "$OUT/logs/$L.eval.log" 2>&1
  fi
  date > "$OUT/$L.done"
  echo "$(date '+%F %T') done $L"
}
export -f one
grep -v '^\s*$' "$LINES" | xargs -P "$JOBS" -I{} bash -c 'one "$@" || echo "FAILED {}"' _ {}
