# Variant calls from assemblies, and the SNP-run screen

Two things, both built on the assembly-QC alignment (`references/assembly-qc.md`):

1. **Variant calls**: SNPs and indels for each assembly against the reference, as a gVCF, without a
   whole-genome aligner.
2. **SNP-run screen**: a BED of reference regions where a forced whole-genome alignment (for example
   AnchorWave) tends to produce runs of near-consecutive SNPs that are not real.

Both are newer than the QC commands. Say so when you use them: the calls have been compared with AnchorWave but
are not a validated replacement for it (see "How far to trust it").

## Before you start

Ask the user for every path (binary, reference FASTA or index, assemblies, output directory, and for the screen
optionally a GFF3 of the reference). Check the binary has the commands: `ropebwt3 asmqc-fa` must list `--gvcf`,
and `ropebwt3 asmqc-idx` must print a usage text. If either is missing, the build is too old.

**Names decide everything.** Read this before running:

- An assembly's name is its file name up to the first `.`. Two files such as `LINE_1.hap1.fa` and
  `LINE_1.hap2.fa` therefore get the same name. Give each file a unique name with no `.` and no `_` in it (use
  `-`), by symlinks or copies in a scratch directory; never rename the user's files in place.
- Names must not contain `_`: it separates the assembly name from the chromosome name. `asmqc-fa` rewrites a
  `--ref-name` containing `_` to use `-` and warns; `asmqc-idx` stops with an error.
- **Chromosome names must agree between assembly and reference.** They match after dropping a `chr` prefix (any
  case) and leading zeros: `chr01`, `Chr1` and `1` are the same; `Chromosome01` and `chr01` are not, and accession
  names never match. A mismatch gives almost no calls: in the QC table `frac_mapped` is near 0 and the run prints a
  warning that an assembly has almost no same-chromosome chains. Fix it with renamed copies of the FASTA.

## 1. Variant calls

From FASTA files (one or many assemblies per call; the reference is read once):

```sh
ropebwt3 asmqc-fa -t 16 --gvcf gvcf/ REF.fa lineA.fa lineB.fa > qc.tsv
```

From an existing index, with no FASTA (all assemblies, a list, or named ones):

```sh
ropebwt3 asmqc-idx --ref-prefix=REF -t 16 --gvcf gvcf/ INDEX.fmd > qc.tsv
ropebwt3 asmqc-idx --ref-prefix=REF -t 16 --gvcf gvcf/ --lines names.txt INDEX.fmd > qc.tsv
ropebwt3 asmqc-idx --ref-prefix=REF -t 16 --gvcf gvcf/ INDEX.fmd NAME1 NAME2 > qc.tsv
```

Then compress and index (ropebwt3 does not do this itself):

```sh
for f in gvcf/*.g.vcf; do bgzip -@4 "$f" && bcftools index "$f.gz"; done
```

- **Output:** `gvcf/<name>.g.vcf` per assembly: SNPs, indels and reference blocks. A base with no alignment has no
  record, so "same as the reference" and "unknown" stay distinct. `qc.tsv` is the usual QC table.
- **`asmqc-idx` needs** `INDEX.fmd`, `INDEX.fmd.len.gz` and the entry points (`--isa FILE`, or it derives them from
  `INDEX.fmd.ssa` at start-up). It does not use the lift. Its output is the same as `asmqc-fa` on the FASTAs the
  index was built from. Whole assemblies only; it cannot be limited to a region.
- **Cost (maize, 2.1 Gb):** from FASTA about 3-5 minutes and 8-9 GB per assembly; from an 88-assembly index about
  5 minutes of start-up once, then 7-8 minutes per assembly, about 19 GB. Tell the user before starting a batch.
- **What gets no calls:** sequence on another chromosome, on unplaced scaffolds, or with no anchors (repeat-only
  regions); a contig-level assembly without chromosome names.

## 2. SNP-run screen

Scripts are in the repository's `scripts/genic-prescreen/` (see its `README.md` for every option). They need
Python with numpy (pandas for the gene tables), `bcftools` and `bgzip`.

Many assemblies against one reference, from FASTA (runs the calls above, then the screen):

```sh
scripts/genic-prescreen/prescreen_from_fasta.sh -r REF.fa -n REF-NAME -l lines.tsv -o OUT -t 16 -j 4 \
    [-g REF.gff3] -b /path/to/ropebwt3 -p python -B bcftools -Z bgzip
```

`lines.tsv` has one assembly per line: `name<TAB>fasta`. From an existing index use `prescreen_from_index.sh`
(same idea, `-x INDEX.fmd -r REF`). On gVCFs that already exist, run `genic_prescreen.py --gvcf X.g.vcf.gz --bed`.

- **Main output:** `OUT/prescreen/<name>.vs-<REF>.flagged.bed`, one row per flagged region (chrom, start, end,
  class, then line, reference and genes). The file starts with comment lines naming the line and the reference.
- **Classes:** `snp_cluster` (5 or more SNPs within 10 bp), `deletion` and `replacement` (10 bp or longer). The
  last two mean "no base-for-base alignment here", not necessarily missing sequence; most of their length is in
  events of 1 kb or more.
- **Across lines:** `OUT/recurrence.vs-<REF>.bed` gives, for each region, how many lines flag it. Regions flagged in
  nearly every line point at the reference itself.
- **With a GFF:** per-gene tables and a genes x lines matrix.
- It resumes: finished lines are skipped when the same command is run again.
- **Cost:** the calls above, plus 1-2 minutes and 1-2 GB per assembly for the screen.

## How far to trust it

- Where both align, the calls agree closely with AnchorWave. Where sequence is diverged or rearranged, this caller
  reports a deletion or replacement and AnchorWave often reports a dense run of mismatches, so SNP counts here are
  lower.
- The screen's flags were set on maize: on 7 maize assemblies they found 93% of AnchorWave's near-consecutive SNP
  runs in genes, but only about one flagged gene in five actually had such a run. On one cassava pair they found
  84%. Treat a flag as "be cautious here", not as proof of an error.
- Report the numbers you measured, and say plainly that results outside maize are not validated.

The full description is in the repository's `docs/variant-calls.md`, `docs/asmqc-guide.md` and
`scripts/genic-prescreen/README.md`; if this
file and the binary's usage text disagree, trust the usage text and fix the skill.
