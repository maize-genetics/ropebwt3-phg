#!/usr/bin/env bash
# Pilot run of `ropebwt3 regsnp` followed by the Python checks; prints one scorecard row.
#   run_c_pilot.sh LABEL [extra regsnp options...]
# Outputs in $O/c_steps/LABEL (regsnp files) and $O/pilot_c_LABEL (pickles, merge, metrics).
set -euo pipefail
LABEL=$1; shift
: "${RUN_ROOT:?set RUN_ROOT to the run directory (holds impute27/, panel/, phase2/)}"
IMP=$RUN_ROOT/impute27; O=$IMP/proto_snps; PAN=$RUN_ROOT/panel
GFF=$RUN_ROOT/phase2/genecad_gff/Td-FL_9056069_6-REFERENCE-PanAnd-2.0a_GeneCAD_final.gff
W="$(cd "$(dirname "$0")/../.." && pwd)"; P=$W/proto/tripsacum_snps; D=$O/pilot_c_$LABEL
mkdir -p $O/c_steps/$LABEL $D
${BIN:-$W/ropebwt3-dev} regsnp -t 16 -a $IMP/snp27v2/assemblies_fasta.tsv -L $PAN/panel.k50_s200.lift -l $PAN/panel.len.txt \
    -b $O/c_regsnp/pilot.bed -F $O/fai -o $O/c_steps/$LABEL/r "$@" 2> $O/c_steps/$LABEL/regsnp.log
python3 $P/c2pickle.py --prefix $O/c_steps/$LABEL/r --bed $O/c_regsnp/pilot.bed --gff $GFF --assemblies $IMP/snp27v2/assemblies_fasta.tsv \
    --fai-dir $O/fai --out $D > /dev/null
cp $O/pilot/gene_models.tsv $D/
python3 $P/merge.py --in $D --genes $O/pilot_genes.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv --gff $GFF --out $D 2> $D/merge.log
python3 $P/metrics.py --in $D --genes $O/pilot_genes.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv --gff $GFF --models $D/gene_models.tsv --out $D > $D/metrics.log 2>&1
python3 $P/discordance.py --in $D --genes $O/pilot_genes.tsv --gff $GFF --out $D/discordance.txt > /dev/null
python3 $P/cds_indels.py --in $D --models $D/gene_models.tsv --gff $GFF --assemblies $IMP/snp27v2/assemblies_fasta.tsv > $D/cds_indels.txt
python3 $P/scorecard.py --label $LABEL --dir $D --timing $O/c_steps/$LABEL/r.timing.tsv --genes $O/pilot_genes.tsv
