#!/usr/bin/env bash
# Genic SNP-run prescreen straight from an existing ropebwt3 pangenome index (no assembly FASTA, no AnchorWave).
#   1. ropebwt3 asmqc-idx  -> one gVCF + chains per requested assembly (pairwise vs the reference taxon)
#   2. bgzip + index the gVCFs
#   3. genic_prescreen.py per assembly -> <line>.intervals.tsv, <line>.genes.tsv
#   4. gene_matrix.py -> genes x assemblies matrix of the per-gene score (only with -g)
#
# usage:
#   prescreen_from_index.sh -x IDX.fmd -r REF_TAXON -o OUT_DIR [-g GENES.gff3] [options] (all | TAXON [TAXON ...])
# options:
#   -l FILE   taxa list file (one per line) instead of names on the command line
#   -i FILE   entry points (.isa); default <IDX.fmd>.isa if present, else asmqc-idx derives them from <IDX.fmd>.ssa
#   -t INT    threads for asmqc-idx [8]
#   -j INT    parallel genic_prescreen.py jobs [4]
#   -a BIN    awscore_runs binary (optional; enables the forced-alignment estimate for replacements)
#   -b BIN    ropebwt3 binary with asmqc-idx [ropebwt3]
#   -p BIN    python with numpy [python3];  -B BIN bcftools [bcftools];  -Z BIN bgzip [bgzip]
#   -e STR    extra genic_prescreen.py arguments, e.g. "--genic cds"
# Needs next to IDX.fmd: IDX.fmd.len.gz and IDX.fmd.isa (or pass -i), or IDX.fmd.ssa. The .lift files are NOT used:
# asmqc-idx re-derives pairwise anchors (unique in the reference AND in that assembly), as the FASTA route does.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
T=8; J=4; ISA=""; AWS=""; RB=ropebwt3; PY=python3; BC=bcftools; BZ=bgzip; EXTRA=""; LIST=""
while getopts "x:r:g:o:l:i:t:j:a:b:p:B:Z:e:" o; do
  case $o in x) IDX=$OPTARG;; r) REF=$OPTARG;; g) GFF=$OPTARG;; o) OUT=$OPTARG;; l) LIST=$OPTARG;; i) ISA=$OPTARG;;
    t) T=$OPTARG;; j) J=$OPTARG;; a) AWS=$OPTARG;; b) RB=$OPTARG;; p) PY=$OPTARG;; B) BC=$OPTARG;; Z) BZ=$OPTARG;; e) EXTRA=$OPTARG;;
    *) sed -n '2,20p' "$0"; exit 1;; esac
done
shift $((OPTIND - 1))
: "${IDX:?-x IDX.fmd}" "${REF:?-r REF_TAXON}" "${OUT:?-o OUT_DIR}"; GFF=${GFF:-}
mkdir -p "$OUT/gvcf" "$OUT/chains" "$OUT/logs"
. "$HERE/portable.sh"
[ -z "$ISA" ] && [ -s "$IDX.isa" ] && ISA="$IDX.isa"
sel=()
if [ -n "$LIST" ]; then sel=(--lines "$LIST");
elif [ "${1:-all}" != "all" ]; then sel=("$@"); fi
args=(--ref-prefix="$REF" -t "$T" --gvcf "$OUT/gvcf" --chains "$OUT/chains/all.chains.tsv")
[ -n "$ISA" ] && args+=(--isa "$ISA")
if [ ${#sel[@]} -gt 0 ] && [ "${sel[0]}" = "--lines" ]; then
  timev "$RB" asmqc-idx "${args[@]}" --lines "$LIST" "$IDX" > "$OUT/qc.tsv" 2> "$OUT/logs/asmqc-idx.log"
else
  timev "$RB" asmqc-idx "${args[@]}" "$IDX" "${sel[@]}" > "$OUT/qc.tsv" 2> "$OUT/logs/asmqc-idx.log"
fi
# split chains per taxon (asm_seq = <taxon>_<contig>)
awk -F'\t' -v d="$OUT/chains" 'NR==1{h=$0; next} {t=$4; sub(/_.*/, "", t); f=d "/" t ".chains.tsv";
  if (!(f in seen)) {print h > f; seen[f]=1} print >> f}' "$OUT/chains/all.chains.tsv"
ls "$OUT/gvcf"/*.g.vcf | sed 's#.*/##; s#\.g\.vcf$##' > "$OUT/taxa.txt"
while read -r L; do
  "$BZ" -f -@ "$T" "$OUT/gvcf/$L.g.vcf" && "$BC" index -f "$OUT/gvcf/$L.g.vcf.gz"
done < "$OUT/taxa.txt"
ASMQC_DIR="$OUT/gvcf" GFF="$GFF" CHAINS_DIR="$OUT/chains" AWSCORE="$AWS" JOBS="$J" PYTHON="$PY" BCFTOOLS="$BC" EXTRA="$EXTRA" \
  "$HERE/run_lines.sh" "$OUT/taxa.txt" "$OUT/prescreen"
[ -s "$GFF" ] && "$PY" "$HERE/gene_matrix.py" --run-dir "$OUT/prescreen" --lines "$OUT/taxa.txt" --out "$OUT/gene_by_assembly_score.tsv"
echo "done: $OUT/prescreen/<line>.intervals.tsv, <line>.genes.tsv; matrix $OUT/gene_by_assembly_score.tsv"
