# Tripsacum pangenome SNP / indel prototype

Python prototype: 27 assembled haplotypes -> per-gene variant matrices for association mapping. It will later be
rewritten in C inside ropebwt3-phg. Pilot: 1,000 random functional genes (seed 1) plus `chr17_gene_781`, region =
GeneCAD gene span +/- 1 kb on Florida a.

Needs Python 3.9 with numpy and `pywfa` 0.6.0 (`pip install --user pywfa`, WFA2-lib with 2-piece gap-affine), mafft
7.525 (MSA comparison only), samtools (only to build .fai files for FASTAs without one).

## Commands

```bash
RUN_ROOT=/path/to/run_root                        # holds impute27/, panel/, phase2/; the run scripts read it from the environment
SHARING=/path/to/sharing_genes.tsv                # gene sharing table (zea_shared column)
export RUN_ROOT SHARING
IMP=$RUN_ROOT/impute27; O=$IMP/proto_snps; P=$(pwd)   # P = this directory
GFF=$RUN_ROOT/phase2/genecad_gff/Td-FL_9056069_6-REFERENCE-PanAnd-2.0a_GeneCAD_final.gff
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
F=$IMP/pangenome_rb/full; PAN=$RUN_ROOT/panel
# translate the reference CDS of each pilot gene, flag clean models, add zea_shared
python3 $P/gene_models.py --in $O/pilot --genes $O/pilot_genes.tsv --gff $GFF \
    --sharing $SHARING --out $O/pilot/gene_models.tsv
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
make -C ../.. ropebwt3-dev                              # never overwrite ./ropebwt3 while another job uses it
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

### Round 10: mask rule 2 by default, test-suite defects, contiguity columns

```bash
# pilot at several event rates (rule 2 is the default; -T sets the rate)
BIN=$W/ropebwt3-dev10 ./run_c_pilot.sh r12_T0.10 -T 0.10 -X 200000 -p -K -R -Q -M -f
# contiguity of a run (pickles of c2pickle.py; each gene its own unit) -> one line of first-level metrics
python3 contig_scan.py --pkl-dir RUN/genes --genes-bed GENES_5COL.bed --gff $GFF --assemblies ASM --fai-dir FAI --out-dir RUN/contig --workers 8
python3 contig_metrics.py --dir RUN/contig [--out FILE]      # end_to_end, cds_whole, genes_whole_all_carriers, masked Mb CDS/UTR/intron
python3 gw_summary.py --run old=PREFIX_A --run new=PREFIX_B --out FILE   # rows by type, aligned share, clustered SNPs, indel length spectrum
```
Mask rule 2 (`-y 2`, now the default): in 100-bp windows with >= 50 aligned columns, events / aligned columns >= `-T`
(0.10) is masked; an event is a mismatch or one gap opening of any length; between-anchor gaps at >= 0.20. Columns
where the reference or the haplotype has N are neither aligned columns nor events (so an N run no longer masks its
neighbours). `-y 1` gives the old rule (identity of all columns, indel bases counted, < 0.85) and reproduces the frozen
calls byte for byte. T = 0.10 is a first choice, not calibrated: the simulated panel passes every truth test equally
at T = 0.08, 0.10, 0.12 and 0.15 (its diverged blocks are 15-30% substitutions only, far above every T, and its
ordinary sequence is far below), so it cannot place T; the pilot shows the trade-off (CHANGES below).
contig_scan.py, contig_common.py and contig_report.py are copied from the expression repository (machine paths
removed); contig_metrics.py turns contig_scan.py output into scorecard columns; run_all.sh writes them into scorecard.tsv.
`common.REF` can be set with `REGSNP_REF` (run_all.sh sets it from the first line of the assemblies file).

Naming requirement: `ropebwt3 lift --ref-prefix=NAME` selects reference sequences by name prefix, so no assembly name may
begin with the reference name (with `--ref-prefix=REF_`, no other assembly may be called `REF_...`); `regsnp` now stops
with an error when an assembly name begins with the reference name.

## CHANGES (regsnp v2, tag regsnp-v2-2026-12-12, against regsnp-frozen-2026-12-12)

- Default diverged-block mask is rule 2 at T = 0.10 (was rule 1, identity < 0.85). Plainly: **more of each gene is
  aligned and called, and the sister-gamete check gets worse.** Pilot (1,001 genes): end-to-end gene x haplotype cells
  0.611 -> 0.840, whole CDS 0.830 -> 0.937, genes whole in every carrier 0.224 -> 0.523, aligned share (24) 0.905 ->
  0.930; T020 closest pair 0.026 -> 0.039 per kb and two-of-three 0.940 -> 0.917; T007 per kb up by 0.01 to 0.02 (all
  genes) and 0.005 (without clustered genes); indels of 16-49 bp are called (before: none), SNPs with >= 10 others within
  50 bp 0.0035 -> 0.0000, INS >= 10 kb 309 -> 453. `-y 1` restores the frozen calls exactly.
- N in the reference or a haplotype no longer counts in the mask (rule 2): only the N positions are missing.
- Joint table carriers kept as bit sets of any width: matrices with more than 32 haplotypes were wrong from the 33rd
  column on (the 27-haplotype panel was not affected).
- `regsnp` stops when an assembly name begins with the reference name (lift `--ref-prefix` is a prefix match).
- Unchanged and still open: a tandem duplicate whose copy in place carries its own variants while the second copy
  matches the reference at those places is aligned to the second copy (tier 1 expected failure; see the test note).
- Scorecard rows (run_all.sh) carry contiguity columns; new tier 3 contiguity tests; tests that documented the fixed
  defects are ordinary tests now.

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

## Tests

```bash
./run_tests.sh --fast     # tiers 1 and 2, about 1 s
./run_tests.sh --all      # adds tier 3 (simulated panel, mutation tests, private pilot hook), about 25 s on 8 threads
./run_tests.sh --all -k tandem --tsv table.tsv -v      # a subset; the table as a file; one line per finished test
```
Prints one table (test, expected, measured, result) and exits non-zero when a test fails. Needs Python 3 with numpy
and the built `ropebwt3-dev` (never rebuilt by the tests). Everything is built in a temporary directory (kept in
`$REGSNP_TEST_TMP` when set); at most `$REGSNP_TEST_THREADS` threads (default 8). The test modules in `tests/` also run
under `python3 -m unittest` and pytest. No real sequence is in the repository: fixtures and the simulated panel are
random sequence from a fixed seed.

**Toy panel** (`tests/build_toy_panel.sh ASSEMBLIES.tsv OUT_DIR`): `ropebwt3 build -d` on all FASTAs (reference first)
-> `panel.fmd`; `ropebwt3 ssa -s8`; names and lengths in index order -> `panel.fmd.len.gz` and `panel.len.txt`;
`ropebwt3 lift --ref-prefix=REF_ -k 50 -s 200` -> `panel.lift`. FASTA headers are `NAME_CONTIG`. A 5-haplotype, 250 kb
panel takes 0.2 s, the 15-haplotype, 2.5 Mbp simulated panel 9 s.

**Result words**: pass; FAIL; xfail = a known issue: the test is written from the documented behaviour, the code
disagrees, the note under the table says how (it turns into XPASS, which is red, when the code starts to agree, so
the mark gets removed); skip.

### Tier 1: unit fixtures (`tests/make_fixtures.py`, `tests/test_tier1_units.py`)

Reference + 4 haplotypes, one region of 2 to 5 kb per case, each in its own 12 kb slot. Expected rows come from the
planted edit and the documented rules; the tests assert the exact rows of the joint table, the exact genotype codes
and, where it matters, the exact aligned intervals.

| test | what it guards |
|---|---|
| snp, two_adjacent_snps | a substitution is one row; a run of substitutions is split into single rows (association tests one site at a time) |
| snp_next_to_indel | two alignments score the same; whichever is written, both carriers get the same two rows |
| homopolymer_indel, dinucleotide_indel | slippage alleles: carriers that differ by a nearby substitution share one left-aligned row; -1, +1 and +2 units are separate rows; another insertion at the site is coded 2 |
| indel_and_snp_in_tract | haplotype-aware left alignment: a substitution inside the tract does not split the deletion into two representations |
| insertion_at_region_start, deletion_across_region_end | a call that needs a base outside the region is dropped and its span leaves the aligned intervals (-1 for that haplotype, never a half-written event, never 0) |
| large_events | 50 bp is the boundary of symbolic `<INS>` / `<DEL>` with length |
| mid_size_indels | indels of 16 to 49 bp are documented as spelled-out del / ins rows |
| same_insertion_5pct / 30pct | one transposon insertion with slightly different length in two assemblies is one row; clearly different lengths are two rows, the other carrier coded 2 |
| diverged_block (+ `-D`) | 300 bp at 70% identity is not forced into substitution calls: unaligned (-1), calls outside intact; with `-D` typed as `<DIV>` alleles |
| absent_copy, copy_on_other_contig | a haplotype without the region (or with it on another contig) is missing (-1), not reference |
| tandem_duplicate, dispersed_duplicate | the copy in place is aligned, the extra copy is an `<INS>` (or ignored when elsewhere) |
| tandem_duplicate_copy_in_place_with_own_variants (xfail) | the same when the copy in place carries the haplotype's own variants and the second copy is older |
| n_bases, n_run_20 | N in an assembly is missing data at the N positions only |
| identical | no rows where nothing differs |

### Tier 2: invariants, zero tolerance (`tests/invariants.py`, `tests/test_tier2_invariants.py`)

`python3 tests/invariants.py --prefix PREFIX --assemblies ASSEMBLIES.tsv --regions REGIONS.bed [--fai-dir DIR]` checks any
run: genotype codes in {-1, 0, 1, 2} and count columns equal to the matrix; reference column 0, no reference calls,
reference aligned end to end; rows of a region contiguous, sorted, no duplicate key except `<INS>` rows of different
length and `<DIV>` rows; **rebuild**: reference + the calls inside every aligned interval spell a sequence found, in
order, in the haplotype window of that cell; **repeats**: in every simple repeat +- 5 bp, haplotypes aligned over the
window that spell the same sequence carry the same calls; **joint**: the joint table equals the one rebuilt from the
per-haplotype calls and intervals (`tests/joint.py`). The test module runs them on the tier 1 runs (with and without
`-D`) and on the simulated panel, and adds: a copy of the reference under another name gives 0 calls and all 0;
two runs and 1 against 8 threads give byte-identical sites, matrix, calls and intervals; 40 haplotypes (each row has its one carrier).

### Tier 3a: simulated panel with planted biology (`tests/simulate_panel.py`, `tests/score.py`, `tests/test_tier3_sim.py`)

`python3 tests/simulate_panel.py OUT_DIR [--seed N]` (1 s, numpy only) writes a 2.5 Mbp random genome in 3 contigs with
160 gene models (valid ORFs, GT..AG introns, UTRs, both strands), 8 haplotypes on a coalescent tree (the reference is
the root; events sit on branches, so clades share them), two plants (P1 = leaves P1a, P1b; P2 = P2a, P2b) with 3
gametes each (1 to 2 crossovers per contig), FASTAs, `genes.gff`, `methylation.tsv`, `labels.tsv`, `crossovers.tsv`,
`truth_events.tsv` / `truth.tsv` (per haplotype, reference coordinates, the caller's documented representation) and
`expected.json` (parameters and what they predict). Planted, every value a first choice (`PARAM` in the script):
substitution diversity 0.8% between two haplotypes, all three changes equally likely; C>T at methylated CpG 8 x
(methylated share 0.3 in gene bodies, 0.6 in region flanks, 0.7 elsewhere); slippage in every isolated homopolymer
(>= 5) and di / tri repeat (>= 4 units) at rate 0.006 x (units / minimum)^2.5 per unit time, 85% one-unit changes;
non-repeat indels of 1 to 12 bp at 1/6 of the substitution rate, and 160 of 20 to 45 bp; 70 transposon insertions
of 6 families (120 bp to 9.5 kb, terminal inverted repeats or LTRs, target site duplication 3 to 9 bp; 60 older copies
sit in the reference), 30 large deletions (50 bp to 2 kb), 40 diverged blocks (100 to 2,000 bp at 15 to 30%), 4
tandem gene duplications (gene +- 1.5 kb, copy 3% diverged), one 40 kb segment missing in one haplotype, 400 bp
replaced by 1,000 N in another; in CDS, nonsynonymous changes kept 25%, stop gains 2%, frameshifts 50% on leaf
branches and 5% on internal ones; start, stop and splice sites never hit. Events do not overlap, and carriers of a
tandem duplicate keep the reference sequence in the copy in place (so the truth has one representation; the tier 1
xfail covers the case this leaves out).

`python3 tests/score.py SIM_DIR PREFIX` scores a run. Against the truth (planted value 1.0 or 0 unless stated; the
threshold is the tolerance): substitutions found >= 0.995 and false <= 0.01 per kb; indels found >= 0.98 (non-repeat)
and >= 0.95 per repeat class (mono, di, tri), false <= 0.01 per kb; 20 to 45 bp indels >= 0.98; transposon insertions
(position exact, length within 5%) and large deletions >= 0.95, false <= 0.002 per kb; genotypes at planted sites
>= 0.999; aligned share >= 0.97; regions inside the missing segment all -1 with no interval; N gap not aligned, rest
of the region aligned; diverged blocks (>= 20%, >= 300 bp) unaligned in carriers and aligned in the others, `<DIV>`
rows with `-D`; tandem-duplicated genes without false calls. From the caller's output alone (reference, GFF,
methylation table and gamete labels are the only other inputs; the truth is used only to print the planted value):

| test | biology | planted value, tolerance |
|---|---|---|
| bio_tsd_at_breakpoints | a transposon insertion repeats its target site; a breakpoint off by a few bp loses it | TSD >= 3 bp at >= 0.9 of large insertions; <= 0.1 at breakpoints moved 3, 7, 11 bp (chance 0.016) |
| bio_cpg_methylated_ct | deamination: C>T at methylated CpG | share ratio (1 - e^(-8k)) / (1 - e^(-k)) = 7.8, k = mu/3 x tree length; +- 25% |
| bio_pin_pis | purifying selection on proteins; needs the right frame | piN/piS 0.25 +- 0.08, and piN below intron diversity |
| bio_inframe_shared_vs_private | frameshifts are removed with time: indels shared by >= 2 unrelated haplotypes are mostly in frame | shared - private > 0.2; each within 0.15 of the truth table (about 0.8 and 0.3) |
| bio_slippage_rises_with_tract_length, bio_slippage_one_unit | replication slippage | variable share rises over length bins in mono, di, tri (longest >= 1.5 x shortest); one-unit rows >= 0.75 |
| bio_sisters_two_of_three | three gametes of a plant hold two copies | two identical in >= 0.95 of regions (crossovers inside a region are the rest) |
| bio_gamete_vs_parent_copy | a gamete is a mosaic of its parent's copies | <= 0.05 differing rows per kb, 0 in >= 0.95 of regions |

### Tier 3a': contiguity (`contig_scan.py`, `contig_metrics.py`, `tests/test_tier3_contig.py`)

The simulated run through c2pickle.py and contig_scan.py (each gene region its own unit). Gene x haplotype cells whose
gene span touches no planted diverged block, missing segment or N gap of that haplotype: aligned end to end >= 0.98
and whole CDS aligned >= 0.98 (planted 1.0); cells holding a planted diverged block >= 300 bp: not end to end >= 0.9
(the metric sees breaks); contig_metrics.py writes all its columns. Tolerances are first choices.

### Tier 3b: mutation tests (`tests/mutate.py`, `tests/test_tier3_mutations.py`)

Each damages one thing and asserts which tests turn red and which stay green: (i) `regsnp -i 0` (the existing option
that switches the diverged-block mask off) -> truth_diverged_blocks_unaligned and the tier 1 diverged_block check;
(ii) `<INS>` / `<DEL>` breakpoints moved 3 bp -> large insertions, large deletions, TSD share, rebuild; (iii) repeat
indels written at the right end of the tract in every second haplotype -> indel sensitivity in mono, di, tri, the
repeats invariant, gamete against parent copy (rebuild stays green: the sequence is still spelled); (iv) CDS moved
1 bp -> piN/piS.

### Tier 3c: private pilot hook (`tests/test_tier3_private.py`)

`REGSNP_PRIVATE_PILOT=DIR ./run_tests.sh --all` runs `run_all.sh` on the inputs listed in `DIR/pilot.conf` (KEY=VALUE:
ASSEMBLIES, LIFT, LENS, REGIONS, GFF, FAI_DIR; optional SHARING, EXTRA, THREADS, LABEL, OUT_DIR) and compares the
scorecard row with `DIR/bands.tsv` (column, item, low, high). Skipped when the variable is not set. Inputs, bands and
outputs of a private data set stay outside the repository.

### Another caller through the suite

Anything that writes, for one prefix, `sites.tsv`, `geno.npy` (int8 rows x haplotypes), `geno.names`, `intervals.tsv`
and `calls.tsv` in the format at the top of `tests/toylib.py` (the format of "Outputs" above; `cells.tsv` is optional
and only narrows where the rebuild check looks) can be scored: `tests/invariants.py` on any run; `tests/score.py` on
a run over `simulate_panel.py`'s `assemblies.tsv` + `regions.bed`. To run the whole suite, set `REGSNP_RUNNER` to an
executable called as `RUNNER DIR PREFIX THREADS BED [options]` that reads `DIR/assemblies.tsv` (and `DIR/panel.lift`,
`DIR/panel.len.txt`, `DIR/fai` if it wants them) and writes `PREFIX.*`; the options are the ones the tests add
(`-D`, `-i 0`), which another caller may ignore (those tests then fail and say so).
