# Prescreen for AnchorWave-style SNP runs (genes or whole genome)

**Question.** Where would an assembly show runs of consecutive or near-consecutive SNPs against B73 if it were
aligned with AnchorWave (as in PHG gVCFs)? Colleagues see PlantCAD zero-shot score peaks that cluster in such runs
and want to mask or down-weight them without running AnchorWave.

**Idea.** The fast assembly-QC caller (`ropebwt3 asmqc-fa` / `asmqc-idx --gvcf`) pins the alignment with dense
unique 100-mers. Where AnchorWave forces a base-for-base alignment through divergent or non-homologous sequence
(dense SNP runs), this caller usually reports a deletion, a replacement (deletion + inserted sequence), or it also
aligns the stretch and reports dense SNPs itself. The prescreen reads one asmqc gVCF and flags those places.
No AnchorWave, no assembly FASTA, no deep-learning model.

## Files

| file | role |
|---|---|
| `genic_prescreen.py` | the prescreen (one asmqc gVCF -> flagged intervals, per-gene and per-window summaries) |
| `awscore_runs.c` | quick forced global alignment under AnchorWave's scoring (ksw2), used for the replacement ESTIMATE columns |
| `prescreen_from_index.sh` | one command from an existing ropebwt3 pangenome index (runs `asmqc-idx`, then the prescreen) |
| `run_lines.sh` | many lines in parallel from existing asmqc gVCFs (optionally + validation) |
| `prescreen_from_fasta.sh` | many assembly FASTAs vs one reference FASTA: asmqc-fa -> gVCF -> prescreen `--bed` -> recurrence (+ gene matrix), resumable |
| `recurrence_bed.py` | many `<line>.flagged.bed` of one reference -> per-segment count of lines flagged (+ merged regions flagged in >= N lines) |
| `run_table.py` | one row per line of a `prescreen_from_fasta.sh` run: gVCF coverage, flagged n/bp per class, wall time + peak RSS per step |
| `gene_matrix.py` | genes x assemblies matrix of the per-gene score |
| `eval_aw.py`, `summarize.py` | validation against AnchorWave gVCFs (truth runs, recall/precision, run character, estimate reliability) |

Build the estimator once (run `make` in the repository root first so that `ksw2_extd2_sse.o` and `kalloc.o` exist; ROPEBWT3_SRC = repository root):

```sh
gcc -O2 -I$ROPEBWT3_SRC awscore_runs.c $ROPEBWT3_SRC/ksw2_extd2_sse.o $ROPEBWT3_SRC/kalloc.o -o awscore_runs
```

## Running

From existing asmqc gVCFs (`ropebwt3 asmqc-fa --gvcf` or `asmqc-idx --gvcf`):

```sh
python genic_prescreen.py --gvcf LINE.g.vcf.gz --out-prefix out/LINE \
    [--gff B73.gff3] [--chains LINE.chains.tsv] [--awscore ./awscore_runs] [--peaks peaks.bed] [--bcftools bcftools]
```

From an existing ropebwt3 index (no FASTA): one command, assemblies by name (or `all`):

```sh
prescreen_from_index.sh -x IDX.fmd -i IDX_b12.isa -r B73 -g B73.gff3 -o OUT -t 8 -j 4 -a ./awscore_runs \
    -b /path/to/ropebwt3  -p python  -B bcftools  -Z bgzip   Zm-Oh43-REFERENCE-NAM-1-0 Zm-Mo17-REFERENCE-CAU-2-0
#   or  -l taxa.txt   or  all
```

It writes `OUT/gvcf/<taxon>.g.vcf.gz`, `OUT/chains/<taxon>.chains.tsv`, `OUT/qc.tsv`, `OUT/prescreen/<taxon>.*`
and `OUT/gene_by_assembly_score.tsv` (per-gene score, one column per assembly).
Needs next to the `.fmd`: `.fmd.len.gz`, and the entry points (`-i X.isa`; without it asmqc-idx derives them
from `.fmd.ssa` at start-up). The `.lift` files are **not** used: asmqc-idx re-derives pairwise anchors
(unique in B73 and in that assembly), which is why its output equals the FASTA route. asmqc-idx can be limited
to named assemblies (taxa on the command line or `--lines`), not to regions: every requested assembly is called
whole-genome (the prescreen then reads only the parts it needs).

Options of `genic_prescreen.py` (defaults in brackets): `--genic gene|cds|flank` [gene; whole gene body],
`--flank` [1000], `--biotypes` [protein_coding; `all`], `--similar-ratio` [0.5], `--clusters` [`10:100,5:10,8:20`],
`--near-ins` [`200,2000,20000`], `--est-max-len` [5000], `--window` [1 Mb], `--score-classes`
[`replacement_similar_length,snp_cluster`], `--chroms` [chr1..chr10]. Without `--gff` the whole genome is
screened (intervals + per-window summary only).

**Cost of the index route** (88-line maize index, 3 assemblies, `-t 7`, machine at load 55-70 on 64 cores):
asmqc-idx 29.7 min wall for 3 lines = 5.4 min reference extraction + anchor table once, then ~7-8 min per assembly
(~5 min of it extracting the assembly from the FMD); peak RSS 19 GB of which ~10.6 GB is the memory-mapped FMD
(shared between processes). Then bgzip + index ~1 min and the prescreen (genes) ~1.2 min and ~1 GB per assembly.
Checked on Oh43 (NAM), Ia453 (8,450 contigs) and BS16 (QIN): gVCF records identical to those from the FASTA route and the
prescreen outputs identical to those made from the pre-made gVCFs. The genes x assemblies matrix is a cheap
join of the per-gene tables (seconds), so it is written automatically when a GFF is given.

Genome-wide mode (no `--gff`) is slower and larger: 6-16 min and 3-6.5 GB per assembly on the loaded machine
(chr10 alone 16 s / 1.4 GB when the machine was quieter).

### Many assembly FASTAs vs one reference FASTA

```sh
prescreen_from_fasta.sh -r REF.fa[.gz] -n REF_NAME -l lines.tsv -o OUT -t 16 -j 4 [-g REF.gff3[.gz]] [-m rename.tsv] [-M 5] [-D] \
    -b /path/to/ropebwt3 -p python -B bcftools -Z bgzip
```

`lines.tsv` = `name<TAB>fasta` (names dash-only: asmqc takes the taxon from the file name up to the first '.', and
'_' separates taxon from chromosome; the FASTA is symlinked as `OUT/in/<name>.fa`). One `asmqc-fa` per line (the
reference is re-read each time, ~15 s for a 650 Mb genome; `asmqc-fa` also accepts several assemblies per call).
Writes `OUT/prescreen/<name>.vs-<REF>.{flagged.bed,intervals.tsv,windows.tsv,summary.json[,genes.tsv]}`,
`OUT/gvcf/`, `OUT/chains/`, `OUT/qc/`, `OUT/logs/*.time` (`/usr/bin/time -v` per step), `OUT/recurrence.vs-<REF>.bed`
and with `-g` `OUT/gene_by_line_score.vs-<REF>.tsv`. Resumable: lines with `OUT/done/<name>.done` are skipped.
`-D` deletes each gVCF after its prescreen.

**Chromosome names must agree.** asmqc calls a chain syntenic (and writes gVCF records for it) only when the
assembly and reference chromosome labels match after dropping a case-insensitive `chr` prefix and leading zeros
(`chr01` == `Chr1` == `1`, but `Chromosome01` != `chr01` and accession names like `GWHERLK00000002` never match).
Check `qc.tsv` (`frac_mapped` ~0 and every chain classed `scaffold` = mismatch). Fix by renamed copies of the
FASTAs; for a renamed reference give `-m` (`name_in_REF.fa<TAB>original_name`): the gVCF and chains are renamed back
while compressing, so all outputs are in the original reference names (and match its GFF).

### Recurrence across lines

```sh
recurrence_bed.py -o recurrence.vs-REF.bed [--min-lines N | --min-frac F] A.vs-REF.flagged.bed B.vs-REF.flagged.bed ...
```

Cuts the reference into segments of constant coverage and writes those flagged in >= 1 line: chrom, start, end,
n_lines, frac_lines, n_snp_cluster, n_deletion, n_replacement (each line counted once per segment, even where its
own intervals overlap). With `--min-lines`/`--min-frac` also `recurrence.vs-REF.min<N>.bed` = merged regions
flagged in >= N lines (chrom, start, end, max_n_lines). Refuses files whose `# reference` headers differ.
Pure python, no dependencies.

## Outputs

`OUT.intervals.tsv` (0-based start, end exclusive, B73 coordinates), one row per flagged interval:

| class | meaning |
|---|---|
| `replacement_similar_length` | B73 run deleted and assembly sequence inserted at the same point, min/max length >= `--similar-ratio` (0.5 = ratio window 0.5-2) |
| `replacement_other` | replacement with very different lengths |
| `deletion` | B73 bases deleted, nothing inserted at that spot (`near_inserted_bp_<w>` = assembly bp inserted within w bp) |
| `unaligned` | B73 bases with no record (outside every syntenic chain; `chain_context` = other_chr / scaffold / syn_inv if a non-syntenic chain covers >= half of it) |
| `inverted_aligned` | aligned bases from a chain against the chromosome's main orientation (INV flag) |
| `snp_cluster` | where asmqc aligned: union of windows with >= k SNPs in w bp; `settings_met` lists which `--clusters` settings hold, `max_in_<w>bp`, `longest_run` (SNPs with <= 2 bp gaps) |

Other columns: `genes`, `genic_bp`, `cds_bp`/`utr_bp`/`intron_bp`/`flank_bp` (with `--gff`), `deleted_bp`,
`inserted_bp`, `length_ratio`, `inv_frac`. **Estimate columns (`est_*`, replacements with both sides
<= `--est-max-len`)**: global alignment of the deleted B73 sequence against the inserted sequence under AnchorWave's
scoring: `est_snps`, `est_identity`, `est_longest_run`, `est_max_in_10bp/20bp/100bp`, Ts/Tv, gaps, penalties
(aligned vs replacement). These are ESTIMATES; see validation for how far to trust them. Predicted SNP positions:
`OUT.pred_snps.tsv.gz`.

`OUT.genes.tsv` (with `--gff`): per gene `genic_bp`, bp and fraction per class, `flagged_bp/frac` (any class),
`n_intervals`, `largest_block_bp`, `est_snps_in_flagged` (estimated SNPs in replacements + asmqc SNPs in
clusters), and **`score` = fraction of the gene's bases in the `--score-classes`** (sorted by score).

`OUT.windows.tsv`: per window bp and count per class. `OUT.summary.json`: counts, settings, run time, peak RSS.

**Peaks (optional, `--peaks FILE`)**: BED/TSV with columns chrom, start (0-based), end, optional name; lines starting
with `#`, `track` or `chrom` are skipped. Writes `OUT.peaks.tsv` (each peak: flagged classes, interval ids,
genes overlapped, distance to nearest flagged interval) and counts in `summary.json`.

## Validation against AnchorWave

See `VALIDATION.md` (numbers, recommended setting, caveats).
