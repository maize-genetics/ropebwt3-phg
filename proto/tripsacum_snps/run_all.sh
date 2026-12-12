#!/usr/bin/env bash
# From inputs to sites + matrix + scorecard row, with every path an argument.
#
#   run_all.sh -a ASSEMBLIES.tsv -L PANEL.lift -l PANEL.len.txt -b REGIONS.bed -g GENES.gff -F FAI_DIR -o OUT_DIR \
#       [-t THREADS] [-s SHARING.tsv] [-B ROPEBWT3_BINARY] [-x "EXTRA REGSNP OPTIONS"] [-n LABEL]
#
# ASSEMBLIES.tsv  name <TAB> fasta per line; the first line is the reference (the lift's --ref-prefix name)
# PANEL.lift      ropebwt3 lift file built on the panel index; PANEL.len.txt its sequence names in lift order
# REGIONS.bed     chrom start(0-based) end name; one region per gene, name = the gene ID in GENES.gff (gene +- 1 kb
#                 is what the pilot used); regions may overlap
# GENES.gff       GFF3 with gene / mRNA / CDS / five_prime_UTR / three_prime_UTR rows (first mRNA per gene is used)
# FAI_DIR         directory holding NAME.fai for FASTAs without a .fai beside them
# SHARING.tsv     optional table with columns gene and zea_shared (only for the "Zea-shared" split of the coding table)
# The regsnp options default to the round-7 configuration (-X 200000 -p -K -R -Q -M -f); -x adds more (e.g. -D -E 0.01).
# Outputs in OUT_DIR: r.sites.tsv + r.geno.npy (the C joint table, start-to-matrix timed in r.timing.tsv), per-gene
# pickles in genes/, sites.tsv + geno.npz (merge.py, gene-annotated), metrics.txt, discordance.txt, cds_indels.txt,
# scorecard.tsv (with the contiguity columns of contig_metrics.py: end to end, whole CDS, genes whole in every carrier,
# masked Mb by CDS / UTR / intron). The gamete checks in metrics/discordance use the Tripsacum truth-set names in common.py (T007 parent
# copies and gametes, T020 gametes, T066p gametes): edit those lists for another species.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../.." && pwd)
T=16; SH=""; BIN="$ROOT/ropebwt3-dev"; EXTRA=""; LABEL=run
while getopts "a:L:l:b:g:F:o:t:s:B:x:n:" c; do
  case $c in a) ASM=$OPTARG;; L) LIFT=$OPTARG;; l) LENS=$OPTARG;; b) BED=$OPTARG;; g) GFF=$OPTARG;; F) FAI=$OPTARG;; o) OUT=$OPTARG;;
    t) T=$OPTARG;; s) SH=$OPTARG;; B) BIN=$OPTARG;; x) EXTRA=$OPTARG;; n) LABEL=$OPTARG;; *) echo "bad option" >&2; exit 1;; esac
done
for v in ASM LIFT LENS BED GFF FAI OUT; do [ -n "${!v:-}" ] || { echo "missing -$v (see the header of $0)" >&2; exit 1; }; done
mkdir -p "$OUT"
export REGSNP_REF=$(head -1 "$ASM" | cut -f1)      # the reference name for the Python checks (common.py)
( echo gene; cut -f4 "$BED" ) > "$OUT/genes.tsv"
t0=$(date +%s)
"$BIN" regsnp -t "$T" -X 200000 -p -K -R -Q -M -f -J $EXTRA -a "$ASM" -L "$LIFT" -l "$LENS" -b "$BED" -F "$FAI" -o "$OUT/r" 2> "$OUT/regsnp.log"
t1=$(date +%s)
python3 "$HERE/c2pickle.py" --prefix "$OUT/r" --bed "$BED" --gff "$GFF" --assemblies "$ASM" --fai-dir "$FAI" --out "$OUT" > "$OUT/c2pickle.log"
python3 "$HERE/merge.py" --in "$OUT" --genes "$OUT/genes.tsv" --assemblies "$ASM" --gff "$GFF" --out "$OUT" 2> "$OUT/merge.log"
python3 "$HERE/gene_models.py" --in "$OUT" --genes "$OUT/genes.tsv" --gff "$GFF" ${SH:+--sharing "$SH"} --out "$OUT/gene_models.tsv" --n-random 0 > "$OUT/gene_models.log"
python3 "$HERE/metrics.py" --in "$OUT" --genes "$OUT/genes.tsv" --assemblies "$ASM" --gff "$GFF" --models "$OUT/gene_models.tsv" --out "$OUT" > "$OUT/metrics.log" 2>&1
python3 "$HERE/discordance.py" --in "$OUT" --genes "$OUT/genes.tsv" --gff "$GFF" --out "$OUT/discordance.txt" > /dev/null
python3 "$HERE/cds_indels.py" --in "$OUT" --models "$OUT/gene_models.tsv" --gff "$GFF" --assemblies "$ASM" > "$OUT/cds_indels.txt"
awk -v OFS='\t' '{print $1, $2, $3, $4, $4}' "$BED" > "$OUT/genes_units.bed"      # contiguity: each gene region is its own unit
python3 "$HERE/contig_scan.py" --pkl-dir "$OUT/genes" --genes-bed "$OUT/genes_units.bed" --gff "$GFF" --assemblies "$ASM" --fai-dir "$FAI" \
    --out-dir "$OUT/contig" --workers "$T" > "$OUT/contig_scan.log" 2>&1
python3 "$HERE/contig_metrics.py" --dir "$OUT/contig" --out "$OUT/contig_metrics.tsv" > /dev/null
python3 "$HERE/scorecard.py" --header --label "$LABEL" --dir "$OUT" --timing "$OUT/r.timing.tsv" --genes "$OUT/genes.tsv" --contig "$OUT/contig_metrics.tsv" > "$OUT/scorecard.tsv"
t2=$(date +%s)
echo "regsnp (start to sites + matrix) $((t1 - t0)) s; checks $((t2 - t1)) s" | tee "$OUT/run_all.time"
cat "$OUT/scorecard.tsv"
