#!/usr/bin/env bash
# Second alignment target trial: regsnp (v2 settings, unchanged) on a per-gene panel built by target2_panel.py, then
# the standard pickle / merge / metrics / contiguity steps with the panel's reference name.
#   run_target2.sh PANEL_DIR OUT_DIR [THREADS]
# PANEL_DIR from target2_panel.py ref + tests/build_toy_panel.sh (assemblies.tsv, regions.bed, genes.gff, panel.lift,
# panel.len.txt). regsnp options = the v2 pilot run (pilot_c_r12_T0.10): -T 0.10 -X 200000 -p -K -R -Q -M -f
# (mask rule -y 2 is the default of ropebwt3-dev10).
set -euo pipefail
PD=$1; OUT=$2; T=${3:-12}
W="$(cd "$(dirname "$0")/../.." && pwd)"; P=$W/proto/tripsacum_snps; BIN=${BIN:-$W/ropebwt3-dev10}
mkdir -p "$OUT"
export REGSNP_REF=$(head -1 "$PD/assemblies.tsv" | cut -f1)
( echo gene; cut -f4 "$PD/regions.bed" ) > "$OUT/genes.tsv"
/usr/bin/time -v "$BIN" regsnp -t "$T" -a "$PD/assemblies.tsv" -L "$PD/panel.lift" -l "$PD/panel.len.txt" -b "$PD/regions.bed" \
    -F "$PD/fai" -o "$OUT/r" -T 0.10 -X 200000 -p -K -R -Q -M -f 2> "$OUT/regsnp.log"
python3 "$P/c2pickle.py" --prefix "$OUT/r" --bed "$PD/regions.bed" --gff "$PD/genes.gff" --assemblies "$PD/assemblies.tsv" \
    --fai-dir "$PD/fai" --out "$OUT" > "$OUT/c2pickle.log"
python3 "$P/merge.py" --in "$OUT" --genes "$OUT/genes.tsv" --assemblies "$PD/assemblies.tsv" --gff "$PD/genes.gff" --out "$OUT" 2> "$OUT/merge.log"
python3 "$P/metrics.py" --in "$OUT" --genes "$OUT/genes.tsv" --assemblies "$PD/assemblies.tsv" --gff "$PD/genes.gff" --out "$OUT" > "$OUT/metrics.log" 2>&1 \
    || echo "metrics.py stopped (section e needs whole-codon CDS models; mapped CDS are not); sections a-d are in metrics.txt" >&2
awk -v OFS='\t' '{print $1, $2, $3, $4, $4}' "$PD/regions.bed" > "$OUT/genes_units.bed"
python3 "$P/contig_scan.py" --pkl-dir "$OUT/genes" --genes-bed "$OUT/genes_units.bed" --gff "$PD/genes.gff" --assemblies "$PD/assemblies.tsv" \
    --fai-dir "$PD/fai" --out-dir "$OUT/contig" --workers "$T" > "$OUT/contig_scan.log" 2>&1
python3 "$P/contig_metrics.py" --dir "$OUT/contig" --out "$OUT/contig_metrics.tsv"
