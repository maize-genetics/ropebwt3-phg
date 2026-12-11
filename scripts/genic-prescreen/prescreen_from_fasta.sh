#!/usr/bin/env bash
# Prescreen many assembly FASTAs against ONE reference FASTA (no index): per line
#   1. ropebwt3 asmqc-fa --gvcf --chains (one assembly per call; reference load is ~15 s, so lines run as parallel jobs)
#   2. bgzip + index the gVCF (or, with -m, rename the reference sequences back while compressing)
#   3. genic_prescreen.py --bed  -> <name>.vs-<REF>.flagged.bed / intervals / windows / summary (+ genes with -g)
# then recurrence_bed.py over all lines (and gene_matrix.py with -g).
# Resumable: a line with OUT/done/<name>.done is skipped; a failed step leaves no done file (rerun the same command).
#
# usage: prescreen_from_fasta.sh -r REF.fa -n REF_NAME -l LINES.tsv -o OUT [options]
#   -r FILE  reference FASTA (may be .gz). Chromosome names must match those of the assemblies after asmqc's rule
#            (case-insensitive 'chr' prefix and leading zeros ignored, e.g. chr01 == Chr1); otherwise give a renamed copy + -m
#   -n STR   reference label (dash-only, no '_' or '.'): taxon name in asmqc, file labels <name>.vs-<REF>, BED headers
#   -l FILE  name<TAB>fasta per line (name dash-only, unique; the FASTA is symlinked as OUT/in/<name>.fa)
#   -o DIR   output directory
#   -t INT   total threads [16];  -j INT parallel lines [4] (asmqc-fa gets -t T/J each)
#   -m FILE  rename map 'name_in_REF.fa<TAB>original_name': gVCF + chains are renamed back to the original names
#   -g FILE  reference GFF3 (optional, may be .gz): per-gene tables + genes x lines score matrix
#   -c STR   --chroms for genic_prescreen.py [covered = every contig with gVCF records]
#   -e STR   extra genic_prescreen.py arguments [--biotypes all]
#   -M INT   also write recurrence regions flagged in >= INT lines (recurrence_bed.py --min-lines)
#   -D       delete the gVCF after a successful prescreen (keeps qc, chains, prescreen outputs)
#   -b BIN ropebwt3 [ropebwt3]   -p BIN python with numpy (+pandas for -g) [python3]   -B BIN bcftools   -Z BIN bgzip
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
T=16; J=4; MAP=""; GFF=""; CHROMS=covered; EXTRA="--biotypes all"; MINL=""; DEL=0
RB=ropebwt3; PY=python3; BC=bcftools; BZ=bgzip
while getopts "r:n:l:o:t:j:m:g:c:e:M:Db:p:B:Z:" o; do
  case $o in r) REF=$OPTARG;; n) RN=$OPTARG;; l) LIST=$OPTARG;; o) OUT=$OPTARG;; t) T=$OPTARG;; j) J=$OPTARG;;
    m) MAP=$OPTARG;; g) GFF=$OPTARG;; c) CHROMS=$OPTARG;; e) EXTRA=$OPTARG;; M) MINL=$OPTARG;; D) DEL=1;;
    b) RB=$OPTARG;; p) PY=$OPTARG;; B) BC=$OPTARG;; Z) BZ=$OPTARG;; *) sed -n '2,28p' "$0"; exit 1;; esac
done
: "${REF:?-r REF.fa}" "${RN:?-n REF_NAME}" "${LIST:?-l LINES.tsv}" "${OUT:?-o OUT}"
case $RN in *_*|*.*) echo "reference name '$RN' must not contain '_' or '.'" >&2; exit 1;; esac
REF=$(readlink -f "$REF"); OUT=$(mkdir -p "$OUT" && cd "$OUT" && pwd)
[ -n "$MAP" ] && MAP=$(readlink -f "$MAP"); [ -n "$GFF" ] && GFF=$(readlink -f "$GFF")
mkdir -p "$OUT"/{in,gvcf,chains,qc,prescreen,logs,done}
TPJ=$(( T / J )); [ "$TPJ" -lt 1 ] && TPJ=1
# validate the list once
awk -F'\t' 'NF<2 || $1 ~ /[_.]/ || seen[$1]++ {print "bad or duplicate line name: " $0; bad=1} END{exit bad}' "$LIST" >&2
cut -f1 "$LIST" > "$OUT/lines.txt"
[ -n "$MAP" ] && awk -F'\t' '{print $1 "\t" $2}' "$MAP" > "$OUT/rename.txt"
export HERE OUT REF RN TPJ MAP GFF CHROMS EXTRA DEL RB PY BC BZ
. "$HERE/portable.sh"

one() {
  set -euo pipefail
  N=$1; FA=$2; P="$N.vs-$RN"; L="$OUT/logs/$P"
  [ -e "$OUT/done/$N.done" ] && return 0
  ln -sfn "$(readlink -f "$FA")" "$OUT/in/$N.fa"
  if [ ! -s "$OUT/gvcf/$P.g.vcf.gz.csi" ]; then
    mkdir -p "$OUT/gvcf/$P.tmp"
    timev -o "$L.asmqc.time" "$RB" asmqc-fa --ref-name "$RN" -t "$TPJ" --gvcf "$OUT/gvcf/$P.tmp" \
      --chains "$OUT/chains/$P.chains.raw.tsv" "$REF" "$OUT/in/$N.fa" > "$OUT/qc/$P.qc.tsv" 2> "$L.asmqc.log"
    if [ -n "$MAP" ]; then
      timev -o "$L.bgzip.time" "$BC" annotate --rename-chrs "$OUT/rename.txt" --threads 2 -Oz \
        -o "$OUT/gvcf/$P.g.vcf.gz" "$OUT/gvcf/$P.tmp/$N.g.vcf"
      awk -F'\t' -v OFS='\t' -v p="${RN}_" 'NR==FNR{m[p $1]=p $2; next} FNR>1 && ($1 in m){$1=m[$1]} {print}' \
        "$OUT/rename.txt" "$OUT/chains/$P.chains.raw.tsv" > "$OUT/chains/$P.chains.tsv"
    else
      timev -o "$L.bgzip.time" "$BZ" -@ 2 -c "$OUT/gvcf/$P.tmp/$N.g.vcf" > "$OUT/gvcf/$P.g.vcf.gz"
      mv "$OUT/chains/$P.chains.raw.tsv" "$OUT/chains/$P.chains.tsv"
    fi
    rm -rf "$OUT/gvcf/$P.tmp" "$OUT/chains/$P.chains.raw.tsv"
    timev -o "$L.index.time" "$BC" index -f "$OUT/gvcf/$P.g.vcf.gz"
  fi
  g=(); [ -n "$GFF" ] && g=(--gff "$GFF" --whole-genome)
  timev -o "$L.prescreen.time" "$PY" "$HERE/genic_prescreen.py" --gvcf "$OUT/gvcf/$P.g.vcf.gz" \
    --out-prefix "$OUT/prescreen/$P" --chains "$OUT/chains/$P.chains.tsv" --ref-prefix "$RN" --ref-name "$RN" \
    --line-name "$N" --chroms "$CHROMS" --bed --bcftools "$BC" "${g[@]}" $EXTRA > "$L.prescreen.log" 2>&1
  [ "$DEL" = 1 ] && rm -f "$OUT/gvcf/$P.g.vcf.gz" "$OUT/gvcf/$P.g.vcf.gz.csi"
  date '+%F %T' > "$OUT/done/$N.done"
  echo "$(date '+%F %T') done $N"
}
# errexit is ignored inside an '||' list, so one() runs in its own bash under errexit and the '||' stays outside;
# a failed step leaves no done file
one_safe() {
  bash -c 'set -euo pipefail; one "$1" "$2"' _ "$1" "$2" && return 0
  echo "$1" >> "$OUT/failed.txt"
  echo "FAILED $1 (see $OUT/logs/$1.vs-$RN.*; rerun the same command to retry)" >&2
}
export -f one one_safe
# xargs waits for its own children; no process-name polling
rm -f "$OUT/failed.txt"
awk -F'\t' 'NF>=2{print $1; print $2}' "$LIST" | xargs_lines -n 2 -P "$J" bash -c 'one_safe "$1" "$2"' _
# summaries over the lines that finished
ls "$OUT/done" | sed 's/\.done$//' | grep -Fxf - "$OUT/lines.txt" > "$OUT/lines.done.txt" || true
[ -s "$OUT/lines.done.txt" ] || { echo "no line finished" >&2; exit 1; }
sed "s#^\(.*\)\$#$OUT/prescreen/\1.vs-$RN.flagged.bed#" "$OUT/lines.done.txt" > "$OUT/beds.txt"
mm=(); [ -n "$MINL" ] && mm=(--min-lines "$MINL")
"$PY" "$HERE/recurrence_bed.py" --list "$OUT/beds.txt" -o "$OUT/recurrence.vs-$RN.bed" "${mm[@]}"
[ -n "$GFF" ] && "$PY" "$HERE/gene_matrix.py" --run-dir "$OUT/prescreen" --lines "$OUT/lines.done.txt" --suffix ".vs-$RN" \
  --out "$OUT/gene_by_line_score.vs-$RN.tsv"
echo "$(wc -l < "$OUT/lines.done.txt") of $(wc -l < "$OUT/lines.txt") lines done; outputs in $OUT/prescreen, $OUT/recurrence.vs-$RN.bed"
# the summaries above cover the lines that finished; a failed line still makes the run exit 1
if [ -s "$OUT/failed.txt" ]; then
  echo "$(wc -l < "$OUT/failed.txt") line(s) failed, listed in $OUT/failed.txt" >&2
  exit 1
fi
