#!/usr/bin/env bash
# All functional genes (gene span +/- 1 kb, overlapping regions merged into units) x 27 haplotypes with `ropebwt3 regsnp`,
# then per-gene pickles (per chromosome, 16 in parallel), merge.py --dedupe, metrics. Stage times in $G/stage_times.tsv.
set -euo pipefail
: "${RUN_ROOT:?set RUN_ROOT to the run directory (holds impute27/, panel/, phase2/)}"
IMP=$RUN_ROOT/impute27; O=$IMP/proto_snps; PAN=$RUN_ROOT/panel
: "${SHARING:?set SHARING to the gene sharing table (sharing_genes.tsv)}"
GFF=$RUN_ROOT/phase2/genecad_gff/Td-FL_9056069_6-REFERENCE-PanAnd-2.0a_GeneCAD_final.gff
W="$(cd "$(dirname "$0")/../.." && pwd)"; P=$W/proto/tripsacum_snps; G=$O/genes_all; T=$G/stage_times.tsv
mkdir -p $G/split $G/logs
st() { echo -e "$1\t$(date +%s.%N)" >> $T; }
: > $T; st start
/usr/bin/time -v $W/ropebwt3-dev regsnp -t 16 -X 200000 -a $IMP/snp27v2/assemblies_fasta.tsv -L $PAN/panel.k50_s200.lift -l $PAN/panel.len.txt \
    -b $G/units.bed -F $O/fai -o $G/regsnp 2> $G/logs/regsnp.log
st regsnp_done
# split regsnp output by chromosome (region -> chromosome from units.bed), keeping order
for f in calls intervals cells; do
  awk -F'\t' -v D=$G/split -v F=$f 'NR==FNR{c[$4]=$1; next} FNR==1{h=$0; next} {o=D"/"c[$1]"."F".tsv"; if(!(o in s)){print h > o; s[o]=1} print > o}' $G/units.bed $G/regsnp.$f.tsv
done
cut -f1 $G/units.bed | sort -u > $G/split/chroms.txt
for c in $(cat $G/split/chroms.txt); do
  awk -v c=$c '$1==c' $G/units.bed > $G/split/$c.units.bed; awk -v c=$c '$1==c' $G/genes.bed > $G/split/$c.genes.bed
  for f in calls intervals cells; do [ -e $G/split/$c.$f.tsv ] || head -1 $G/regsnp.$f.tsv > $G/split/$c.$f.tsv; done
done
st split_done
cat $G/split/chroms.txt | xargs -P 16 -I{} sh -c "python3 $P/c2pickle.py --prefix $G/split/{} --bed $G/split/{}.units.bed --gene-bed $G/split/{}.genes.bed \
    --gff $GFF --assemblies $IMP/snp27v2/assemblies_fasta.tsv --fai-dir $O/fai --out $G > $G/logs/c2pickle_{}.log 2>&1"
st c2pickle_done
/usr/bin/time -v python3 $P/merge.py --dedupe --in $G --genes $G/genes_list.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv --gff $GFF --out $G 2> $G/logs/merge.log
st merge_done
python3 $P/gene_models.py --in $G --genes $G/genes_list.tsv --gff $GFF --sharing $SHARING \
    --out $G/gene_models.tsv --n-random 0 > $G/logs/gene_models.log 2>&1
st models_done
/usr/bin/time -v python3 $P/metrics.py --in $G --genes $G/genes_list.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv --gff $GFF --models $G/gene_models.tsv --out $G > $G/logs/metrics.log 2>&1
st metrics_done
python3 $P/discordance.py --in $G --genes $G/genes_list.tsv --gff $GFF --out $G/discordance.txt > /dev/null 2> $G/logs/discordance.log
python3 $P/cds_indels.py --in $G --models $G/gene_models.tsv --gff $GFF --assemblies $IMP/snp27v2/assemblies_fasta.tsv > $G/cds_indels.txt 2> $G/logs/cds_indels.log
st checks_done
