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

### Follow-up steps (gene models, copy location, discordance)

```bash
F=$IMP/pangenome_rb/full; PAN=/local/workdir/esb33/tripsacum_grits/panel
# translate the reference CDS of each pilot gene, flag clean models, add zea_shared
python3 $P/gene_models.py --in $O/pilot --genes $O/pilot_genes.tsv --gff $GFF \
    --sharing /home/esb33/tripsacum-freezing-expression/results/impute27/pangenome/sharing_genes.tsv --out $O/pilot/gene_models.tsv
# ropebwt3 mem hits of the pilot genes (8 chunks in parallel), then the collinearity tie rule
for c in 0 1 2 3 4 5 6 7; do zcat $F/q_$c.mem.gz | awk -F'\t' 'NR==FNR{S[$1]=1;next} {i=index($1,"_"); if(substr($1,1,i-1) in S) print}' \
    $O/relocate/pilot_idx.txt - | gzip -1 > $O/relocate/hits_$c.mem.gz & done; wait
python3 $P/relocate.py --near 0.98 --hits "$O/relocate/hits_*.mem.gz" --gene-list $F/genes_all.tsv --genomes $PAN/genomes.tsv \
    --cells $IMP/pangenome_rb/rb_presence_cells.tsv --genes $O/pilot_genes.tsv --out $O/relocate/cells_relocated_near098.tsv
# synteny of each located copy against the panel lift; failing cells become missing
python3 $P/synteny.py --lift $PAN/panel.k50_s200.lift --lens $PAN/panel.len.txt --cells $O/relocate/cells_relocated_near098.tsv \
    --genes $O/pilot_genes.tsv --gff $GFF --out $O/relocate/cells_syn_reloc098.tsv
# then align_call.py --cells $O/relocate/cells_syn_reloc098.tsv --out $O/pilot_syn, merge.py, metrics.py --models ...
python3 $P/discordance.py --in $O/pilot_syn --genes $O/pilot_genes.tsv --gff $GFF --out $O/pilot_syn/discordance.txt
```
(`pilot_idx.txt` = query indices of the pilot genes in `$F/genes_all.tsv`.)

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
aligned; repeat-representation window = repeat +/- 5 bp. Tie rule: clusters >= 0.98 x best coverage are near-ties,
nearest to the midpoint of the neighbouring genes' copies (up to 5 genes each side, cov_in_place >= 0.5) wins.
Synteny: lift anchors in 50 kb reference flanks, nearest 3 per side, on the copy's side (1 kb + cluster excess
overlap) within 2 d + 20 kb, >= 2 per side or >= 3 total with >= 1 per side; reference passes if its copy overlaps
its gene +/- 20 kb. Discordance: clustered gene = >= 5 calls and > 1 per kb; homopolymer run >= 5.

### Round 3: lift-guided locating, diagnostics, failure gallery

```bash
python3 $P/relocate.py ... --clusters-out $O/relocate/clusters.tsv          # every k-mer cluster (coverage >= 0.05)
python3 $P/liftlocate.py --lift $PAN/panel.k50_s200.lift --lens $PAN/panel.len.txt --clusters $O/relocate/clusters.tsv \
    --fallback $O/relocate/cells_syn_reloc098.tsv --cells $IMP/pangenome_rb/rb_presence_cells.tsv --genes $O/pilot_genes.tsv \
    --gff $GFF --out $O/relocate/cells_lift.tsv                               # modes in cells_lift.tsv.modes.tsv
# align_call.py --cells $O/relocate/cells_lift.tsv --out $O/pilot_lift; merge.py; metrics.py --models; discordance.py
python3 $P/cds_indels.py --in $O/pilot_lift --models $O/pilot_lift/gene_models.tsv --gff $GFF \
    --assemblies $IMP/snp27v2/assemblies_fasta.tsv --out-tsv $O/pilot_lift/cds_indels.tsv
python3 $P/clustered.py --in $O/pilot_lift --genes $O/pilot_genes.tsv --gff $GFF --clusters $O/relocate/clusters.tsv \
    --cells $O/relocate/cells_lift.tsv --assemblies $IMP/snp27v2/assemblies_fasta.tsv --fai-dir $O/fai --out-dir $O/pilot_lift/clustered --cap 70
python3 $P/synfail.py --synteny $O/relocate/cells_syn_reloc098.tsv.synteny.tsv --lift $PAN/panel.k50_s200.lift --lens $PAN/panel.len.txt \
    --clusters $O/relocate/clusters.tsv --modes $O/relocate/cells_lift.tsv.modes.tsv --gff $GFF \
    --assemblies $IMP/snp27v2/assemblies_fasta.tsv --fai-dir $O/fai --runs $O/pilot_syn $O/pilot_lift --out $O/pilot_lift/synfail.tsv
python3 $P/failures.py --proto $O --gff $GFF --lift $PAN/panel.k50_s200.lift --lens $PAN/panel.len.txt --out $O/failures
```
Lift-guided cut-offs: flank 50 kb; chain look-back 50, step d(o*c) <= 3 dr + 30 kb, penalty min(1, |dc - dr| / 20 kb);
run >= 3 chain anchors each side; cluster inside the interval +/- 1 kb; interval used as window when <= 3 x region + 20 kb.
Clustered-gene classes: switch <= max(1, 10%) informative positions off with >= 2 each side; low complexity >= 80% of
calls in 300 bp with >= 25% simple repeat or dinucleotide entropy < 3 bits; alternative clusters coverage >= 0.3 (3 per
haplotype), match < 5 calls or <= 1/kb. CDS indels: compensating partner within 30 bp in the same CDS segment; segment
end within 6 bp; plants as in cds_indels.py.

### Round 5: regsnp (C) pilot steps and all functional genes

```bash
make -C /home/esb33/ropebwt3-phg-proto ropebwt3-dev      # never overwrite ./ropebwt3 while another job uses it
./run_c_pilot.sh LABEL [regsnp options]                   # pilot: regsnp -> c2pickle -> merge -> metrics -> discordance -> cds_indels -> scorecard row
./run_c_pilot.sh CD_wide200k -X 200000                    # final configuration (carrier-unique anchors and the diverged-block mask are defaults)
python3 snpchar.py --a RUN_A --b RUN_B --genes $O/pilot_genes.tsv --gff $GFF
python3 biochecks.py --in RUN --genes GENES --gff $GFF --out RUN/biochecks.txt
./run_genes_all.sh                                        # all 33,776 functional genes, merged units ($O/genes_all/units.bed), stage times in stage_times.tsv
```
regsnp cut-offs added: lift anchors dropped when their reference position recurs in the carrier; retry with a 200 kb flank
when a side has no 3-anchor run (-X); diverged-block mask: 100-bp windows < 85% identity (>= 50 counted columns, large
events excluded) and between-anchor gaps < 80% identity (>= 20 columns) are not aligned; calls touching masked/N positions
or straddling a region end are dropped with their original and left-shifted span.

### Round 6: regsnp speed (same calls)

```bash
# all functional genes to sites + matrix in one command (timed path); per-haplotype outputs dropped with -N
./ropebwt3-dev regsnp -t 16 -X 200000 -p -K -R -Q -M -J -N -a $IMP/snp27v2/assemblies_fasta.tsv -L $PAN/panel.k50_s200.lift \
    -l $PAN/panel.len.txt -b $O/genes_all/units.bed -F $O/fai -o OUT      # OUT.sites.tsv, OUT.geno.npy (int8 rows x 27), OUT.geno.names
python3 rebuild.py --in PICKLE_DIR --regions units.bed                     # rebuild check on unit-level pickles (c2pickle.py without --gene-bed)
```
-p locate all cells, then read each assembly in file order (reference in memory); -K skip ksw2 for byte-identical N-free
segments; -Q emit equal-length segments with <= 3 substitutions, none within 10 bp, directly (first choice, uncalibrated;
verified identical to ksw2 on 297,887 pilot segments with -Y); -R reuse the alignment of a haplotype whose sequence,
reference span and fixed points equal an earlier one in the region; -M per-region memo of between-anchor gap alignments
(gaps with lr + la >= 200). -J joint table with merge.py's rules (regions = merged units, no gene annotation). -B (narrow
first band) and -W (shorter sequence as ksw2 target) are kept as options but change calls; off.

### Round 7: fallback locating, <DIV> block alleles, genes + UMR regions

```bash
# genes + UMR candidate regions: UMR region + 200 bp each side (first choice), merged with the gene units
./ropebwt3-dev regsnp -t 16 -X 200000 -p -K -R -Q -M -f -J -D [-N] -a ... -L ... -l ... -b $O/r7/gu/regions.bed -F $O/fai -o OUT
python3 div_checks.py --prefix OUT --pickles PICKLES --regions REGIONS --out FILE    # <DIV>-aware gamete checks, <DIV> rebuild
python3 class_stats.py --prefix OUT --regions REGIONS --umr umr_core.bed --gff $GFF --out FILE   # UMR vs exon/intron/flank
python3 cds_indel_diff.py --a RUN_A --b RUN_B --models gene_models.tsv --gff $GFF
python3 masked_blocks.py --in PICKLES --genes GENES --out FILE; python3 ins_consistency.py --in PICKLES --genes GENES
```
-f (first choices): for no_run / bad_anchor cells, haplotype window from the nearest lift chain anchors (a side without one
extrapolated from the outermost in-region anchor + 20 kb; <= 500 kb); exact 31-mers unique in both the reference span
(region +- 1 kb) and the window, longest increasing chain, end anchors supported by >= 2 anchors within 300 bp on a
diagonal within 20 bp, >= 3 anchors. -D (with -J): masked diverged blocks as <DIV> rows. Block cluster = union of
overlapping masked spans of all haplotypes in a region; allele = the haplotype's full sequence between the bases aligned
to span start - 1 and span end (aligned parts included); reference sequence -> 0 (the reference haplotype always 0);
one row per distinct non-reference sequence (1 this allele, 2 another); -1 when an edge base is not aligned. Rows follow
the region's ordinary rows; alt <DIV>, type DIV, length = reference span, ins_hashes = hash:allele length;
OUT.div_alleles.tsv holds region, span, hash, allele length, carriers, sequence. In <DIV>-aware checks a block cluster is
one event and ordinary rows inside its span are not counted.

## How to score another method or species

`run_all.sh` takes every input as an argument (see its header) and writes sites + matrix + a scorecard row. To score a
different variant caller, convert its output to the per-gene pickles of `align_call.py` (fields per haplotype:
status, variants `(pos0, ref, alt, type, length, hash, inserted)`, aligned `intervals` (0-based half-open), alignment
`blocks` `(ref start, hap start, cigar)` and `hapseq`; `asmqc2pickle.py` and `c2pickle.py` are two examples) and run
merge.py, metrics.py, discordance.py, cds_indels.py and scorecard.py on that directory.

| check | script | input it needs | what it tells |
|---|---|---|---|
| self check | metrics.py (a) | the reference as one of the haplotypes | false calls and unaligned bases on identical sequence |
| rebuild | metrics.py (a2), rebuild.py, div_checks.py | pickles with blocks + hapseq; <DIV> side file | calls + reference spell each haplotype exactly |
| parent vs gametes | metrics.py (b), discordance.py | a parent assembled as two copies plus gametes of it (here T007) | discordance per kb, by class, clustered genes |
| sister gametes | metrics.py (c), discordance.py | >= 3 gametes of one diploid plant (here T020) | two of three identical, closest pair per kb |
| presence / aligned share | metrics.py (d) | haplotype list; which are full assemblies (here all but T066p) | aligned and present share per haplotype |
| coding classes, pi, piN/piS | metrics.py (e), gene_models.py | GFF gene models; optional zea_shared table | annotation counts, pi by class, start/splice changes |
| CDS indels in frame | cds_indels.py, cds_indel_diff.py | gene models; plant grouping of haplotypes | in-frame share, private vs shared across plants |
| repeat representations | metrics.py | — | identical local sequence called the same way |
| large-insertion consistency | ins_consistency.py | — | same insertion called at different positions |
| masked blocks real? | masked_blocks.py | sister gametes | identity of masked sequence in sisters |
| TE marks, slippage, spectrum | biochecks.py | merged run; plant grouping | TSD/TIR/LTR at large events, repeat-unit changes, CpG C>T |
| UMR vs gene classes | class_stats.py | UMR (or any regulatory) BED, GFF | aligned share, pi, gamete discordance per class |
| orthology of fallback copies | fb_orthology.py | regsnp cells/calls/intervals, regions in genome order | location consistent with neighbouring copies |

Species-specific names (reference, full assemblies, truth-set parents and gametes, one-haplotype-per-plant set, plant
grouping) are in `common.py` (REF, T066, ONE_PER_PLANT), `discordance.py`, `metrics.py`, `cds_indels.py` and
`biochecks.py`; change them for another panel. Every cut-off is a first choice listed in the scripts' headers.
