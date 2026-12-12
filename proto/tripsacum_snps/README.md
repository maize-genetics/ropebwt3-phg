# Tripsacum pangenome SNP / indel prototype

Python prototype: 27 assembled haplotypes -> per-gene variant matrices for association mapping. It will later be
rewritten in C inside ropebwt3-phg. Pilot: 1,000 random functional genes (seed 1) plus `chr17_gene_781`, region =
GeneCAD gene span +/- 1 kb on Florida a.

Needs Python 3.9 with numpy and `pywfa` 0.6.0 (`pip install --user pywfa`, WFA2-lib with 2-piece gap-affine), mafft
7.525 (MSA comparison only), samtools (only to build .fai files for FASTAs without one).

## Commands

```bash
IMP=/local/workdir/esb33/tripsacum_grits/impute27; O=$IMP/proto_snps; P=$(pwd)   # P = this directory
GFF=/local/workdir/esb33/tripsacum_grits/phase2/genecad_gff/Td-FL_9056069_6-REFERENCE-PanAnd-2.0a_GeneCAD_final.gff
mkdir -p $O/fai
# .fai for FASTAs that have none, written to our own directory (the FASTA directories are read only)
while read n f; do [ -e $f.fai ] || samtools faidx --fai-idx $O/fai/$n.fai $f; done < $IMP/snp27v2/assemblies_fasta.tsv

# functional genes (core + near_core in place, RopeBWT, rb mask; asserts 33,776)
python3 $P/functional_genes.py --cells $IMP/pangenome_rb/rb_presence_cells.tsv \
    --assemblies $IMP/snp27v2/genes_assemblies.tsv --genes $IMP/snp27v2/genes_ref.fa --out $O/genes_functional.tsv
# pilot list (1,000 random, seed 1, + chr17_gene_781) and the 100-gene MSA subset
python3 $P/make_pilot.py --functional $O/genes_functional.tsv --out-dir $O
# extract + align + call (one pickle per gene in $O/pilot/genes)
python3 $P/align_call.py --genes $O/pilot_genes.tsv --cells $IMP/pangenome_rb/rb_presence_cells.tsv \
    --assemblies $IMP/snp27v2/assemblies_fasta.tsv --fai-dir $O/fai --gff $GFF --threads 16 --out $O/pilot
# joint table: sites.tsv, geno.npz, aligned_intervals.tsv, hap_alleles.tsv, hap_strings.tsv.gz
python3 $P/merge.py --in $O/pilot --genes $O/pilot_genes.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv \
    --gff $GFF --out $O/pilot
# acceptance metrics a-e, g -> $O/pilot/metrics.txt
python3 $P/metrics.py --in $O/pilot --genes $O/pilot_genes.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv \
    --gff $GFF --out $O/pilot
# MSA route (mafft) vs pairwise route on 100 genes -> $O/msa/msa_summary.txt, msa_compare.tsv
python3 $P/msa_compare.py --in $O/pilot --genes $O/msa_genes.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv \
    --threads 16 --out $O/msa
```

`--norm ref` on `align_call.py` / `msa_compare.py` switches to bcftools-norm-like left normalisation against the
reference alone (kept for comparison in `$O/pilot_refnorm`, `$O/msa_refnorm`; its call sets do not always spell the
haplotype, see metrics a2). Timing: `align_call.py --threads 1 --out $O/pilot_t1` under `/usr/bin/time -v`.

## Outputs

- `sites.tsv`: one row per alt allele (multi-allelic sites split). pos is 1-based VCF style (indels carry the anchor
  base). type SNP / del / ins (< 50 bp) / DEL / INS (>= 50 bp, alt `<DEL>`/`<INS>`, length, INS md5 hashes).
  region_class flank / UTR / intron / CDS / splice_donor / splice_acceptor (own gene's first mRNA), cds_effect,
  in_simple_repeat (homopolymer >= 5 or di/tri repeat >= 4 units within one base of the variant).
- `geno.npz`: `geno` int8 sites x 27 (`names`): 0 ref, 1 alt, -1 missing (needed reference interval not aligned),
  2 another allele of that haplotype overlaps the row (other alt, inside its deletion, different insertion).
- `aligned_intervals.tsv`: per gene x haplotype, 1-based closed reference intervals aligned (deleted bases count as
  aligned; status no_cluster / no_anchor / no_chain / capped give a `.` row).
- `hap_alleles.tsv`, `hap_strings.tsv.gz`: per gene, a haplotype allele id per assembly (identical genotype strings over
  the gene's rows share an id) for imputation: a sample's genotype is the alleles of its two called haplotypes.

## Cut-offs (all first choices, none calibrated)

functional set: cov_in_place >= 0.5, full assemblies share >= 0.80 (24), masked runs >= 20 genes, near_core <= 2
missing; region flank 1 kb; window pad 3 kb + cluster shortfall; orientation k = 21 sampled every 4th window k-mer,
>= 5 sampled shared k-mers; anchors k = 21 unique in region and window, LIS chain; fallback when chain < 4 anchors or
spans < 50% of the region: region-unique k-mers with <= 4 window hits, DP chain (look-back 50, max gap 5 kb, gap cost
0.01 k g + 0.5 log2 g); end anchor support >= 3 chain anchors within 300 bp on a diagonal within 20 bp; end extension
diagonal tolerance 20 + 5% of distance; WFA2 affine2p match 0, mismatch 4, gap open/ext 6/2 and 24/1 (asm5-like),
end-to-end between the end anchors, BiWFA memory mode; score cap 0.25 x longer + |length difference| + 1000 (segments
+ 200); whole alignment up to 30 kb else segments >= 1 kb between chain anchors; large indel >= 50 bp; large INS of one
position are one allele when lengths are within 10%; SNP runs split into single SNPs; adjacent D/I kept as two events;
positions aligned to N masked; simple repeats homopolymer >= 5, di/tri >= 4 units; checks b/c need >= 1 kb jointly
aligned; repeat-representation window = repeat +/- 5 bp.
