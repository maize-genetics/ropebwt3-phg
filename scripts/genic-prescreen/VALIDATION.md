# Validation against AnchorWave (7 lines, 2026-12-04)
\n(The `data/...` and `results/...` paths below are locations in the project where this validation was run, kept as a record; they are not needed to use the scripts.)

Lines: Oh43 (NAM) and Oh43 (CAAS-FIL) as the duplicated-genotype pair, CML103 (tropical NAM), A188, Mo17 (CAU-2),
Ia453 (fragmented, 8,450 contigs), BS16 (QIN). Prescreen input = the asmqc gVCFs in
`data/maizegdb88_variants/idxvar/gvcf/` (asmqc-idx, no `--homology`); truth = the AnchorWave gVCFs in
`data/maizegdb88_variants/anchorwave/gvcf/`. This is a feasibility check on a handful of lines, not a panel survey.
Tables: `results/genic_prescreen/report/genic/` (genes = B73 protein-coding gene bodies, NCBI RefSeq GFF, 33,681
genes) and `.../genome_wide/` (whole chr1-10). All numbers are means over the 7 lines unless stated.

## Truth: AnchorWave SNP runs

Four definitions on AnchorWave SNP positions: `d10in100` >= 10 SNPs in 100 bp; `d5in10` >= 5 in 10 bp;
`d8in20` >= 8 in 20 bp; `consec` >= 5 SNPs with <= 2 bp between neighbours. Overlapping windows are merged into one
run. Headline definition: `d5in10` (near-consecutive).

Inside genes, per line: 12-19k `d5in10` runs touching 9-15% of genes (3,100-5,000 genes), holding 12-15% of genic
AnchorWave SNPs; `d10in100`: 9-16k runs, 15-22% of genes, 27-31% of genic SNPs. BS16 (QIN) has the most.

## How well the prescreen predicts them (genes, `d5in10`)

Recall = share of runs with >= 50% of their SNPs inside a flagged interval of that class. Interval precision = share
of flagged intervals that contain a run SNP. "AW SNPs masked" = share of all genic AnchorWave SNPs that fall in the
flagged bp (the cost if you drop SNPs there); "masked SNPs in runs" = share of those masked SNPs that are run SNPs.

| setting | run recall | gene recall | gene precision | interval precision | AW SNPs masked | masked SNPs in runs |
|---|---|---|---|---|---|---|
| SNP cluster >= 5 in 10 bp | 0.50 | 0.84 | 0.76 | 0.71 | 0.09 | 0.45 |
| SNP cluster, any setting | 0.51 | 0.89 | 0.51 | 0.35 | 0.15 | 0.27 |
| deletion >= 10 bp | 0.33 | 0.77 | 0.18 | 0.02 | 0.10 | 0.59 |
| replacement >= 10 bp (any ratio) | 0.10 | 0.27 | 0.35 | 0.09 | 0.03 | 0.59 |
| replacement ratio 0.5-2 | 0.02 | 0.37 | 0.41 | 0.09 | 0.01 | 0.37 |
| replacement ratio 0.8-1.25 | 0.005 | 0.01 | 0.41 | 0.28 | 0.001 | 0.47 |
| unaligned | 0.002 | 0.01 | 0.14 | 0.05 | 0.002 | 0.09 |
| inverted, aligned | 0.002 | 0.003 | 0.05 | 0.01 | 0.002 | 0.12 |
| union: replacement >= 10 bp + deletion >= 10 bp + SNP cluster (any) + unaligned | 0.94 | 0.99 | 0.20 | 0.12 | 0.28 | 0.41 |
| **union: SNP cluster >= 5 in 10 bp + replacement >= 10 bp + deletion >= 10 bp (recommended)** | **0.93** | **0.98** | 0.21 | 0.14 | 0.21 | 0.53 |
| union: SNP cluster >= 5 in 10 bp + replacement >= 10 bp | 0.60 | 0.89 | 0.55 | 0.49 | 0.12 | 0.48 |

Per line the recommended union recalls 0.91-0.94 of `d5in10` runs and 0.94-0.95 of `d8in20` runs, but only 0.41-0.46 of the looser `d10in100` runs (those sit mostly in clusters below 5-in-10); the broad union (any cluster setting + unaligned) recalls 0.95 of `d10in100` runs (`genic/metrics_d10in100.md`, `focus_lines_recommended.md`).
Where the runs sit in asmqc terms (`d5in10`, genes): 52% in an asmqc SNP cluster (asmqc also aligned the stretch
and called dense SNPs), 33% in an asmqc deletion, 10% in a replacement, 5% aligned with no flag (missed).

Misses: ~5% of runs fall where asmqc aligned the bases with fewer SNPs than the cluster thresholds (mostly CDS:
26% of their SNPs are CDS vs 12% for all runs) or equal to B73. Over-flagging: deletions and long replacements
flag whole deleted segments (mean ~26 Mb of genic bp per line for deletions) of which only a small part becomes an
AnchorWave run (bp precision ~8%); AnchorWave usually also leaves those segments deleted. Counted in SNPs instead
of bp, the deletion class is precise: 59% of AnchorWave SNPs that fall in asmqc-deleted genic bases are run SNPs.
Nearby-insertion filters (`near_inserted_bp_*`) did not separate hit from non-hit deletions usefully (they cut
recall faster than they raise precision).

Genome-wide (`genome_wide/metrics_d5in10.md`) the same union recalls 0.97 of runs but the flagged space is ~900 Mb
per line and masks 66% of all AnchorWave SNPs (most of the genome's AnchorWave SNPs are in asmqc-replaced TE space);
replacements >= 10 bp carry 26% of runs genome-wide vs 10% in genes; SNP clusters 32% vs 51%. The recommended setting below recalls 0.96 of runs genome-wide while masking 58% of all AnchorWave SNPs.

## What the genic runs are

Grouped by the AnchorWave gap-free block (no indel) holding the run: noise-like = block < 300 bp; real-like = block
>= 300 bp at identity >= 0.85; undecided = block >= 300 bp below 0.85. Ts/Tv of real SNPs ~2.4 in earlier work,
random substitutions ~0.5. Genic AnchorWave SNPs outside `d5in10` runs: Ts/Tv 1.68.

| definition | noise-like | real-like | undecided | Ts/Tv all / noise / real |
|---|---|---|---|---|
| d5in10 | 88% | 8% | 4% | 0.60 / 0.58 / 1.04 |
| d8in20 | 91% | 4% | 5% | 0.58 / 0.57 / 1.03 |
| consec | 90% | 6% | 4% | 0.58 / 0.56 / 0.95 |
| d10in100 | 78% | 22% | 0.3% | 1.00 / 0.89 / 2.29 |

Near-consecutive runs inside genes are overwhelmingly alignment noise: short gap-free blocks (median 25-29 bp,
identity ~0.59), Ts/Tv 0.58 (random-like), mostly intronic (70%), 12% CDS. Even the "real-like" near-consecutive
runs have Ts/Tv ~1.0, so they are mixed. Looser `d10in100` runs contain a real component (22%, Ts/Tv 2.29, 0.95
identity blocks). Runs where asmqc also calls a dense cluster are not more real (Ts/Tv 0.69, identity 0.67): both
aligners force through the same divergent sequence. Caveat: a short block that contains a run has low identity by
construction, so the block-identity split is partly circular; Ts/Tv is the independent evidence.

Duplicated genotype (Oh43 NAM vs Oh43 CAAS-FIL): 86-89% of `d5in10` runs of one assembly are also runs in the other,
the same for noise-like (87-89%) and real-like (90-95%) runs. So the noise is reproducible: it is a property of the
sequence pair (non-homologous or very divergent sequence forced into alignment), not of assembly errors, and
reproducibility cannot separate artefacts from real variants here. Replacement-class runs reproduce least (46-72%).
Recurrence across the 7 lines: 365 genes have a `d5in10` run in all 7 lines, 2,711 in at least half
(`genic/top50_genes_7lines_only.md`; candidates for B73 gene-model / paralog problems, 7 lines only).

## The quick forced-alignment estimate (replacements)

`estimate_reliability.md` (genes). Weak overall: Spearman est vs AnchorWave SNP count 0.18 (all), 0.26 (>= 10 bp),
0.47 (>= 100 bp); predicted SNPs at the same base as AnchorWave's: 21-46%. For similar-length replacements >= 10 bp
it predicts AnchorWave's run in 94% of cases (recall) but with ~50% precision and 4.5x too many SNPs (AnchorWave
leaves ~21% of them with no SNP at all). Use it as "a run is likely here", not as a SNP count.

## Recommendation for masking before PlantCAD-type scoring

Mask (or down-weight) AnchorWave SNPs that fall, per assembly, in asmqc SNP clusters of >= 5 SNPs in 10 bp, or in
asmqc deletions / replacements of >= 10 B73 bp. Expected miss rate ~7% of near-consecutive (`d5in10`) runs, costing
~21% of genic AnchorWave SNPs, of which ~53% are run SNPs and most of the rest are AnchorWave-only SNPs in sequence
asmqc calls deleted (noise-like by the earlier genome-wide adjudication). Adding SNP clusters of the looser settings
and unaligned bases buys ~1 point of recall for 7 more points of masked SNPs. Cheaper, more precise
option: SNP clusters >= 5 in 10 bp only (half the runs, 9% of SNPs masked, 71% interval precision).
If the AnchorWave calls are already in hand, finding the runs directly in them (e.g. `eval_aw.py`'s run definitions)
is exact and cheaper than any prescreen; the prescreen is for when they are not.

## Index route (no FASTA, no AnchorWave)

`prescreen_from_index.sh` on the 88-line index for Oh43 (NAM), Ia453 (FL, 8,450 contigs) and BS16 (QIN):
gVCF records identical (md5 of all non-`##` lines, headers identical) to `data/maizegdb88_variants/idxvar/gvcf/`, and
the prescreen intervals / per-gene / predicted-SNP files identical to those made from the pre-made gVCFs (after
making the chain-context tie-break independent of chain-file order; before that one Ia453 interval out of 143k
differed only in that label). Cost in README.md.
