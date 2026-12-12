#!/bin/bash
# Baseline for the scorecard: asmqc-fa --gvcf (this branch's own variant caller) on every panel assembly against Florida a.
# Usage: run_asmqc_baseline.sh ASSEMBLIES_TSV OUT_DIR [THREADS=16]
#   ASSEMBLIES_TSV: name <tab> fasta, first row the reference. One assembly per call so a failure costs one line.
# Writes OUT_DIR/<name>/{qc.tsv,variants.tsv,chains.tsv,gvcf/,time.txt,log.txt}. Inputs are read only.
set -uo pipefail
TSV=$1; OUT=$2; T=${3:-16}; BIN="$(cd "$(dirname "$0")/../.." && pwd)/ropebwt3"
REF=$(head -1 "$TSV" | cut -f2); mkdir -p "$OUT"
ulimit -v 60000000
tail -n +2 "$TSV" | while IFS=$'\t' read -r NAME FA; do
  D=$OUT/$NAME; [ -s "$D/qc.tsv" ] && continue; mkdir -p "$D/gvcf"
  /usr/bin/time -v -o "$D/time.txt" nice -n 10 "$BIN" asmqc-fa -t "$T" --chains "$D/chains.tsv" --variants "$D/variants.tsv" --gvcf "$D/gvcf" "$REF" "$FA" > "$D/qc.tsv.tmp" 2> "$D/log.txt" \
    && mv "$D/qc.tsv.tmp" "$D/qc.tsv" || echo "FAILED $NAME" >> "$OUT/failed.txt"
done
echo done > "$OUT/finished.txt"
