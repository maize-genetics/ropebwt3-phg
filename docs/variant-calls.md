# SNP and indel calls for assemblies: `var`, `asmqc-fa --gvcf`, `asmqc-idx`, and the SNP-run screen

![On-demand variant calling and direct streaming to GWAS](diagrams/varcall-to-gwas.svg)

> **Multi-sample / GWAS streaming?** Use [`ropebwt3 var`](var.md) to query any region (or whole genome) straight
> from the index and stream VCFv4.2, TASSEL HapMap, or numeric dosage directly to stdout. This page covers full
> per-assembly gVCFs (`asmqc-fa --gvcf` / `asmqc-idx --gvcf`) and the SNP-run screen.
>
> Note: `--variants` now emits a consistent **7-column** TSV (`#asm_seq  ref_seq  pos(1-based)  type  ref|ref_len  alt|asm_len  extra`, with `.` for `SNP`/`DEL`/`INS` and the replacement reason code for `REP`).

Two things, both built on the assembly-QC alignment ([asmqc-guide.md](asmqc-guide.md)):

1. **Variant calls**: SNPs and indels of each assembly against the reference, written as a gVCF, without a
   whole-genome aligner. From FASTA files (`asmqc-fa --gvcf`) or from the assemblies already inside an index
   (`asmqc-idx --gvcf`; no FASTA needed).
2. **SNP-run screen**: a BED of reference regions where a forced whole-genome alignment (for example AnchorWave, as
   used for PHG gVCFs) tends to report runs of near-consecutive SNPs that are not real.

The calls have been compared with AnchorWave (below) but are not a validated replacement for it.

## Calls from FASTA

```sh
ropebwt3 asmqc-fa -t 16 --gvcf gvcf/ B73.fa lineA.fa lineB.fa > qc.tsv
for f in gvcf/*.g.vcf; do bgzip -@4 "$f" && bcftools index "$f.gz"; done   # htslib is not linked in
```

The reference is read once per run; assemblies are processed one after another. `qc.tsv` is the usual QC table
([asmqc-guide.md](asmqc-guide.md#reading-the-output)).

## Calls from an index (`asmqc-idx`)

```sh
ropebwt3 asmqc-idx --ref-prefix=B73 -t 16 --gvcf gvcf/ pan.fmd > qc.tsv                    # every assembly
ropebwt3 asmqc-idx --ref-prefix=B73 -t 16 --gvcf gvcf/ --lines lines.txt pan.fmd > qc.tsv   # a list
ropebwt3 asmqc-idx --ref-prefix=B73 -t 16 --gvcf gvcf/ pan.fmd Oh43 Mo17 > qc.tsv           # named ones
```

- **Needs** `pan.fmd`, `pan.fmd.len.gz` and extraction entry points: `pan.fmd.isa` (`ropebwt3 isa`), `--isa FILE`,
  or else they are derived from `pan.fmd.ssa` at start-up. It does **not** use the lift.
- Each selected assembly and the reference are read out of the index into memory and passed to exactly the
  `asmqc-fa` code, so the QC table, chains, variants and gVCFs are the same as `asmqc-fa` on the FASTAs the index
  was built from (byte-identical on the `make test` fixture and on six real maize lines).
- Whole assemblies only; it cannot be limited to a region. Run several processes on disjoint `--lines` lists to
  use more cores; the FMD is memory-mapped and shared between them (`--no-mmap` loads it instead).

## Naming rules

- An assembly's name is its file name up to the first `.` (`_renamed` is dropped). `LINE_1.hap1.fa` and
  `LINE_1.hap2.fa` therefore get the same name: give each file a unique name with no `.` and no `_` (use `-`).
- Names must not contain `_` (it separates assembly and chromosome). `asmqc-fa` rewrites `_` in `--ref-name` to `-`
  and warns; `asmqc-idx` stops with an error.
- **Chromosome names must agree between assembly and reference.** They match after dropping a `chr` prefix (any
  case) and leading zeros: `chr01`, `Chr1` and `1` are the same; `Chromosome01` and `chr01` are not. A mismatch
  gives almost no calls (`frac_mapped` near 0 in `qc.tsv`, and a warning on stderr).

## The gVCF

`DIR/<taxon>.g.vcf` per assembly: every reference base that a syntenic chain aligns is either in a reference block
or in a variant record. Bases with no alignment have **no record** (missing), so "same as the reference" and
"unknown" stay distinct. The conventions follow AnchorWave's maf-to-gvcf converter: haploid GT, left-aligned
indels anchored on the preceding base, replacements as a deletion plus an inserted allele, `ASM_Chr`,
`ASM_Start`, `ASM_End`, `ASM_Strand` giving the assembly position of every record, and flags `INV` and
`ASM_NONCONTIG`. The full format, including the assembly-coordinate rules and their known exceptions, is in
[asmqc-guide.md](asmqc-guide.md#variant-calls-as-gvcf---gvcf-and-straight-from-an-index-asmqc-idx).

**What gets no calls:** sequence on another chromosome, on unplaced scaffolds or in organelle contigs; sequence with
no anchors (repeat-only regions); a contig-level assembly without chromosome names. Inversions on the same
chromosome are called and flagged `INV`.

## Options

`asmqc-fa`, `asmqc-idx` and `asmqc` share the QC options; the table lists them with the `asmqc-fa` / `asmqc-idx`
defaults (from `ropebwt3 asmqc-fa` and `ropebwt3 asmqc-idx` with no arguments).

| Option | Meaning [default] |
|---|---|
| `--ref-prefix STR` | (`asmqc-idx`) reference taxon (sequences named `STR_*`; no `_` in STR) [required] |
| `--lines FILE` | (`asmqc-idx`) taxa to call, one per line [every taxon except the reference] |
| `--isa FILE` | (`asmqc-idx`) entry points [`<idx.fmd>.isa`, else derived from `<idx.fmd>.ssa`] |
| `--no-mmap` | (`asmqc-idx`) read the FMD into memory instead of mmap |
| `--ref-name STR` | (`asmqc-fa`) reference taxon name; `_` becomes `-` [from the file name] |
| `-k INT` | anchor k-mer length [100] |
| `-s NUM` | anchor stride on the reference [200] |
| `-t INT` | threads [8] |
| `-h INT` | chaining look-back in anchors [50] |
| `-n INT` | minimum anchors per chain [3] |
| `--block-diag NUM` | maximum \|assembly gap − reference gap\| between anchors of one block [10000] |
| `--max-gap NUM` | maximum gap between blocks of a syntenic chain [3000000] |
| `--max-gap-off NUM` | the same, for chains to other chromosomes / scaffolds [1000000] |
| `--min-span NUM` | minimum reference span of a kept chain [1000] |
| `--chains FILE` | also write every kept chain (reference span, assembly span, strand, class) |
| `--variants FILE` | also write every SNP and replaced segment on the reference |
| `--gvcf DIR` | write `DIR/<taxon>.g.vcf` per assembly |
| `--homology` | inside replaced segments, align diverged homologous blocks instead of calling them deleted + inserted [off] |
| `--homology-len NUM` / `--homology-id FLOAT` / `--homology-k INT` | block floors and k for `--homology` [300 / 0.85 / 15] |
| `--tight-gap NUM` / `--tight-diag NUM` | collinear-interval limits for the divergence estimate [1000 / 20] |

Experimental environment switches (off by default) are listed in [asmqc.md](asmqc.md#experimental-options-off-by-default).

## The SNP-run screen

Where an assembly is diverged or rearranged, a forced alignment such as AnchorWave often reports a run of
near-consecutive SNPs, while this caller reports a deletion, a replacement or a dense SNP cluster of its own. The
scripts in [scripts/genic-prescreen/](../scripts/genic-prescreen/README.md) read the gVCFs above and write those
places as a BED per assembly, so calls there can be masked or down-weighted.

```sh
# many assembly FASTAs against one reference (runs asmqc-fa --gvcf, then the screen; resumable)
scripts/genic-prescreen/prescreen_from_fasta.sh -r REF.fa -n REF-NAME -l lines.tsv -o OUT -t 16 -j 4 [-g REF.gff3]
# assemblies already in an index (runs asmqc-idx, then the screen)
scripts/genic-prescreen/prescreen_from_index.sh -x pan.fmd -r B73 -o OUT -t 8 -j 4 [-g B73.gff3] Oh43 Mo17
# a gVCF that already exists
python scripts/genic-prescreen/genic_prescreen.py --gvcf LINE.g.vcf.gz --out-prefix out/LINE --bed [--gff B73.gff3]
```

- `lines.tsv` is `name<TAB>fasta`, one assembly per line.
- **Main output** (`prescreen_from_fasta.sh`, or `genic_prescreen.py --bed`; the index route writes
  `OUT/prescreen/<taxon>.intervals.tsv` and gene tables): `OUT/prescreen/<name>.vs-<REF>.flagged.bed`, one row per flagged region, classes `snp_cluster`
  (5 or more SNPs within 10 bp), `deletion` and `replacement` (10 bp or longer). `deletion` and `replacement` mean
  "no base-for-base alignment here", not necessarily missing sequence.
- **Across lines:** `OUT/recurrence.vs-<REF>.bed` counts how many lines flag each region; regions flagged in nearly
  every line point at the reference itself.
- With a GFF: per-gene tables and a genes x lines matrix.

Every option, output column and the validation are in the scripts'
[README](../scripts/genic-prescreen/README.md) and [VALIDATION.md](../scripts/genic-prescreen/VALIDATION.md).

## Accuracy

- **Against AnchorWave, 24 maize NAM founders** (from [asmqc.md](asmqc.md#agreement-with-anchorwave); ratio
  asmqc / AnchorWave on the same assembly files): mapped bp 1.00, identical bp 1.02, inserted bp 1.02, deleted bp
  1.01, insertion + deletion events 0.77, SNPs 0.72 (correlation across lines 0.95-0.99). The SNP shortfall is
  almost all in TE-rich sequence that asmqc calls deleted and AnchorWave aligns to a different nearby copy; lines
  rank the same.
- **SNP-run screen, 7 maize assemblies** (from [VALIDATION.md](../scripts/genic-prescreen/VALIDATION.md)): the
  recommended flag set finds 93% of AnchorWave's near-consecutive SNP runs (5 or more SNPs in 10 bp) in genes and
  98% of the genes that have one, but only about one flagged gene in five actually contains a run (gene precision
  0.21), and it masks 21% of genic AnchorWave SNPs. Treat a flag as "be cautious here", not as proof of an error.
  Outside maize the flags are not validated.

## Run time and memory

| Data | Step | Threads | Time | Peak memory | Source |
|---|---|---|---|---|---|
| maize, one assembly vs B73 (2.1 Gb) | `asmqc-fa` (QC only) | 24 | ~2.2 min | ~7.5 GB | [asmqc.md](asmqc.md) |
| maize, one assembly vs B73 | `asmqc-fa --gvcf` | 8-16 | ~3-5 min | ~8-9 GB | [asmqc-guide.md](asmqc-guide.md) (reported) |
| maize, one assembly, from an index | `asmqc-idx --gvcf` | | `asmqc-fa` + ~1-3 min extraction | + the mapped FMD (10.6 GB for 88 assemblies, shared) | [asmqc-guide.md](asmqc-guide.md) (reported) |
| cassava, 112 assemblies vs the 0.64 Gb v8 reference | `asmqc-fa --gvcf` per assembly | 2 | 163 s mean (124-198 s) | 1.9 GB | measured, `prescreen_from_fasta.sh -t 32 -j 16` |
| | SNP-run screen per assembly | 1 | 91 s mean | 1.8 GB | same run |
| | all 112, 16 at a time | 32 | 37 min wall | | same run |

For comparison, AnchorWave plus gVCF conversion took 90-108 min and ~278 GB per maize line ([asmqc.md](asmqc.md)).
