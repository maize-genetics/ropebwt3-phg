#!/bin/bash
# Baseline for the scorecard: asmqc-fa --gvcf (this branch's own variant caller) on every panel assembly against Florida a.
# Usage: run_asmqc_baseline.sh ASSEMBLIES_TSV OUT_DIR [THREADS=16]
#   ASSEMBLIES_TSV: name <tab> fasta, first row the reference.
# asmqc-fa takes the taxon from the file name (text before the first '.') and matches chromosomes by the text after the
# first '_' of "<taxon>_<sequence name>". Our names break both rules (dots and underscores in names; the two Florida
# FASTAs carry "<haplotype>_chrN" sequence names). So: sequences of FASTAs with prefixed names are rewritten to plain chrN
# into OUT_DIR/fa/, the others are symlinked, and every file is named H00.fa (reference), H01.fa ... with OUT_DIR/names.tsv
# as the key. One assembly per call so a failure costs one line. Inputs are read only.
set -uo pipefail
TSV=$1; OUT=$2; T=${3:-16}; BIN="$(cd "$(dirname "$0")/../.." && pwd)/ropebwt3"
mkdir -p "$OUT/fa"; : > "$OUT/names.tsv.tmp"; i=0
while IFS=$'\t' read -r NAME FA; do
  H=$(printf 'H%02d' $i); echo -e "$H\t$NAME\t$FA" >> "$OUT/names.tsv.tmp"
  if [ ! -e "$OUT/fa/$H.fa" ]; then
    if head -c 200 "$FA" | head -1 | grep -q '_chr'; then sed -E '/^>/ s/^>.*_(chr[0-9A-Za-z]+).*/>\1/' "$FA" > "$OUT/fa/$H.fa.tmp" && mv "$OUT/fa/$H.fa.tmp" "$OUT/fa/$H.fa"
    else ln -s "$FA" "$OUT/fa/$H.fa"; fi
  fi
  i=$((i + 1))
done < "$TSV"
mv "$OUT/names.tsv.tmp" "$OUT/names.tsv"
ulimit -v 60000000
tail -n +2 "$OUT/names.tsv" | while IFS=$'\t' read -r H NAME FA; do
  D=$OUT/$H; [ -s "$D/qc.tsv" ] && continue; mkdir -p "$D/gvcf"
  /usr/bin/time -v -o "$D/time.txt" nice -n 10 "$BIN" asmqc-fa -t "$T" --chains "$D/chains.tsv" --variants "$D/variants.tsv" --gvcf "$D/gvcf" "$OUT/fa/H00.fa" "$OUT/fa/$H.fa" > "$D/qc.tsv.tmp" 2> "$D/log.txt" \
    && mv "$D/qc.tsv.tmp" "$D/qc.tsv" || echo "FAILED $H $NAME" >> "$OUT/failed.txt"
done
echo done > "$OUT/finished.txt"
