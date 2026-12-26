#!/bin/sh
# End-to-end showcase of ropebwt3-phg on the toy pangenome in docs/examples/.
# Run from the repository root after building (`make` or `make omp=0` on macOS).
set -e

RB=./ropebwt3
DIR=docs/examples
IDX=$DIR/pangenome.fmd

# 1. Build the index: static BWT (.fmd), SSA\2 (.ssa), names (.len.gz), LIFT\2 (.lift), and .isa
$RB build -d -o "$IDX" "$DIR/pangenome.fa"
$RB ssa -s8 -o "$IDX.ssa" "$IDX"
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}
     END{if(n)print n"\t"l}' "$DIR/pangenome.fa" | gzip > "$IDX.len.gz"
$RB lift --ref-prefix=B73 -k 31 -s 10 -o "$DIR/pangenome.lift" "$IDX" "$DIR/pangenome.fa"
$RB isa "$IDX"

# 2. Extract sequence straight from the index (no FASTAs): direct & multi-founder --to=ALL
echo "# extract (direct, B73_chr1:250-310):"
$RB extract -M "$IDX" B73_chr1:250-310
echo "# extract (--lift --to=ALL --include-ref, B73_chr1:200-350):"
$RB extract -M --lift="$DIR/pangenome.lift" --ref-prefix=B73 --to=ALL --include-ref "$IDX" B73_chr1:200-350 | head -n 6

# 3. On-demand multi-sample variant calling streamed directly for GWAS (VCF / HapMap / dosage)
echo "# var --fmt=vcf (region B73_chr1:200-400):"
$RB var -M --ref-prefix=B73 --lift="$DIR/pangenome.lift" --fmt=vcf "$IDX" chr1:200-400 | tail -n 5
echo "# var --fmt=dosage:"
$RB var -M --ref-prefix=B73 --lift="$DIR/pangenome.lift" --fmt=dosage "$IDX" chr1:200-400 | tail -n 5

# 4. Read-free assembly haplotype sharing
echo "# hapshare --matrix (-w 300):"
$RB hapshare -M --ref-prefix=B73 --lift="$DIR/pangenome.lift" -w 300 --matrix "$IDX" chr1:0-600

# 5. Read placement with refmap --lift --header (recommended) and --walk (DEPRECATED)
echo "# refmap --lift --header (project; fast, recommended):"
$RB refmap -M --ref-prefix=B73 --max-occ=-1 --lift="$DIR/pangenome.lift" --header "$IDX" "$DIR/queries.fa"

echo "# refmap --walk (DEPRECATED; brackets the breakpoint, no lift needed):"
$RB refmap --ref-prefix=B73 --walk --header "$IDX" "$DIR/queries.fa"

# 6. RNA-seq colinear chaining & PAV breakpoint anchoring
echo "# chain --lift --header:"
$RB chain -M --ref-prefix=B73 --lift="$DIR/pangenome.lift" --header -l 31 "$IDX" "$DIR/queries.fa"
