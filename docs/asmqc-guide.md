# Screening assemblies with `asmqc` — user guide

This guide explains what `ropebwt3 asmqc-fa` and `ropebwt3 asmqc` do, when to use them, and how to run a
screening of new assemblies from start to finish. For the algorithm, every output column and the
validation numbers, see the technical reference [asmqc.md](asmqc.md).

## What it does

You give it a **reference genome** (for maize, B73) and one or more **assemblies**. For each assembly it
reports, chromosome by chromosome:

- **How much of the reference is found, in order, in the assembly** (*mapped*), and how much is missing
  (*gap*).
- **Structural problems**: reference sequence that sits **inverted**, on **another chromosome**, or on
  **unplaced scaffolds** in the assembly — typical signs of a misjoin, a mislabelled chromosome, an
  incomplete chromosome-level assembly, or a real large inversion.
- **Sequence-level differences**: SNPs, insertions and deletions (counts, bp and sizes), and how much of the
  reference aligns base-for-base (*aligned / identical*) versus is absent (*deleted / replaced*).

These are the same kinds of numbers PHGv2 computes from an AnchorWave alignment
(`phg calc-vcf-metrics`), but in minutes instead of hours, with a few GB of memory instead of a few hundred.

| Per maize assembly, 24 threads | `asmqc-fa` | AnchorWave + gVCF |
|---|---|---|
| Time | ~2–3 min | ~1.5–2 h |
| Peak memory | ~7.5 GB | ~280 GB |

## When to use it

- **Before building a pangenome index.** An index cannot have a line removed later without rebuilding it,
  so check every candidate first, review the flags, and build the index only from the lines that pass.
- **As a quick check of any new assembly** against a reference: did a chromosome get truncated, swapped or
  left in scaffolds?
- **To rank assemblies by divergence** (SNP and indel load) when AnchorWave would be too slow for the
  number of candidates.

For **per-assembly gVCFs** from the same alignment engine, pass `--gvcf DIR` (or run `ropebwt3 asmqc-idx --gvcf`
straight from an index; see [variant-calls.md](variant-calls.md)). For **multi-sample SNPs/deletions streamed
directly to GWAS** (VCFv4.2, HapMap, dosage), see [`ropebwt3 var`](var.md). AnchorWave remains the reference
gold standard for full whole-genome gVCF/MAF validation in highly repetitive regions (see
[asmqc.md](asmqc.md#agreement-with-anchorwave)).

## How it works, in one picture

```mermaid
flowchart LR
  A[Reference FASTA<br/>e.g. B73] --> K[Unique 100-mers<br/>every 200 bp]
  B[Assembly FASTA] --> S[Find those 100-mers<br/>in the assembly]
  K --> S
  S --> C[Chain anchors per<br/>chromosome pair]
  C --> G[Align the sequence<br/>between anchors<br/>AnchorWave gap model]
  C --> M[Mapped / inverted /<br/>other-chromosome / scaffold bp]
  G --> V[SNPs, indels,<br/>aligned and deleted bp]
```

1. **Anchors.** Short stretches (100 bp) that occur exactly once in the reference and exactly once in the
   assembly are matched up. Genes and other single-copy sequence give dense anchors; repeats give none.
2. **Chains.** Anchors that follow each other in order on the same chromosome are linked into chains. A
   chain on the matching chromosome is *syntenic*; chains in the opposite orientation, on another
   chromosome, or on a scaffold are reported separately.
3. **Between anchors**, reference and assembly sequence are aligned with the same scoring AnchorWave uses
   (2-piece affine gaps), so a long TE insertion costs about the same as AnchorWave would charge.
   Sequence that has no counterpart is counted as deleted (reference side) and inserted (assembly side).

`asmqc` (no `-fa`) does steps 1–2 only, from an existing pangenome index's `.lift` file — useful for a
structural check of lines that are already indexed, in seconds.

## Quick start

Build ropebwt3 (`make`), then:

```sh
# one candidate
ropebwt3 asmqc-fa -t 24 B73.fa candidate.fa > candidate.qc.tsv

# a batch: the reference's anchor table is built once and reused for every assembly
ropebwt3 asmqc-fa -t 24 --chains batch.chains.tsv --variants batch.variants.tsv \
    B73.fa lineA.fa lineB.fa lineC.fa > batch.qc.tsv

# one row per line with flags for review
python3 scripts/asmqc_summary.py --qc batch.qc.tsv --chains batch.chains.tsv \
    --out-tsv batch.summary.tsv --out-json batch.summary.json
```

**Naming.** Each line is named after its FASTA file (`lineA.fa` → `lineA`; a `_renamed` suffix is
dropped). Chromosomes may be called `chr1`, `chr01`, `Chr1` or `lineA_chr1` — they are matched to the
reference by number. Sequences whose name does not start with `chr` are treated as unplaced scaffolds.

**Resources.** Memory is about the size of the reference plus one assembly in RAM (≈ 7–8 GB for maize)
regardless of batch size, because assemblies are processed one after another. `-t` sets threads; the work
is split by assembly chromosome.

## Reading the output

### Per-chromosome table (`batch.qc.tsv`)

One row per line × reference chromosome, plus an `ALL` row. The columns to look at first:

| Column | What it tells you |
|---|---|
| `frac_mapped` | fraction of the reference chromosome found, in order, on the matching assembly chromosome |
| `other_chr_bp` | reference bp found on a *different* assembly chromosome |
| `scaf_bp` | reference bp found on unplaced scaffolds |
| `inv_bp` | reference bp found inverted on the matching chromosome |
| `numSNPs`, `numIndels` | sequence differences |
| `numBasesInserted`, `numBasesDeleted` | bp present only in the assembly / only in the reference |
| `percentRefAligned` | fraction of the reference aligned base-for-base |

Real example — Oh7B from the NAM founders, where part of chr10 is attached to chr9 in the assembly:

```
taxon  chrom      frac_mapped  inv_bp    other_chr_bp  scaf_bp  numSNPs   numIndels  percentRefAligned
Oh7B   B73_chr9   0.977373     2579600   3435200       300300   1047535   162076     0.662433
Oh7B   B73_chr10  0.712129     48900     44187700      346900   856273    126285     0.445546
```

Only 71% of B73 chr10 is found on Oh7B chr10, and 44 Mb of it is on another chromosome. The chain file
shows where:

```
ref_seq    ref_start  ref_end    asm_seq    asm_start  asm_end    strand  n_anchor  class
B73_chr10  14200      43881100   Oh7B_chr9  13808      43892496   +       51963     other_chr
B73_chr9   3695000    163000900  Oh7B_chr9  43896787   205551066  +       276040    syn
```

The first 43.9 Mb of B73 chr10 forms the start of Oh7B chr9, followed by B73 chr9 — a chr9/chr10 swap in
this assembly.

### One row per line with flags (`batch.summary.tsv`)

`asmqc_summary.py` turns the table into a review list. Each line gets a status — **check**, **note** or
**clean** — and plain-language flags:

```
Oh7B    check  CHECK: chr10: only 71.2% of B73 in syntenic chains; CHECK: chr10: 44.2 Mb on other chromosomes;
               NOTE: chr2: 28.4 Mb inverted at breakpoints shared with CML322, Il14H, P39: likely a real inversion polymorphism
Tzi8    check  CHECK: chr7: 38.5 Mb on unplaced scaffolds
CML322  note   NOTE: chr2: 27.3 Mb inverted at breakpoints shared with Il14H, Oh7B, P39: likely a real inversion polymorphism
B97     clean
```

| Flag | Meaning | Default threshold |
|---|---|---|
| low mapped | a chromosome is poorly represented in order | check < 90%, note < 95% |
| on other chromosomes | misjoin, swap or translocation | check ≥ 10 Mb, note ≥ 5 Mb |
| on unplaced scaffolds | chromosome not fully assembled / placed | check ≥ 10 Mb, note ≥ 5 Mb |
| inverted | large inversion (real or assembly error) | check ≥ 10 Mb, note ≥ 5 Mb |
| shared inversion | the same inversion breakpoints appear in another line of the batch | always a note |
| divergent | SNP-level divergence well above the rest of the batch | note |

Thresholds are options of `asmqc_summary.py` (`--check-mapped`, `--note-mapped`, `--check-mb`,
`--note-mb`, `--genome-mapped`). **Screen lines together**: inversions that recur at the same breakpoints in
independently assembled lines are almost certainly real polymorphisms, and the script can only recognise
them within one batch. Some regions are hard for every assembly (in maize, part of chr6 near the rDNA
array maps at ~93–95%); those show as notes on several lines and can usually be ignored.

### The variant stream (`--variants`)

Every difference with its 1-based reference position:

```
#asm_seq    ref_seq    pos(1-based)  type  ref|ref_len  alt|asm_len
Oh43_chr10  B73_chr10  109202761     SNP   T            C
Oh43_chr10  B73_chr10  109205101     INS   0            30
Oh43_chr10  B73_chr10  110913653     REP   3582         2329         2
```

`REP` (replacement) is a stretch with no alignable counterpart: the reference bp are counted as deleted and
the assembly bp as inserted (the last column is an internal reason code). The file can be large for a whole
batch (~0.5 GB per maize line).

## Variant calls as gVCF (`--gvcf`) and straight from an index (`asmqc-idx`)

`--gvcf DIR` (asmqc-fa and asmqc-idx) writes `DIR/<taxon>.g.vcf` per assembly: every reference base that a
syntenic chain aligns is either inside a reference block or in a variant record; bases with no alignment have
no record (missing, as in a gVCF), so "equal to the reference" and "unknown" stay distinct.

```sh
# from FASTA
ropebwt3 asmqc-fa -t 16 --gvcf gvcf/ B73.fa lineA.fa lineB.fa > qc.tsv
# from a pangenome index: no FASTA; all assemblies, or a subset (names = taxon prefixes in the index)
ropebwt3 asmqc-idx --ref-prefix=B73 -t 16 --gvcf gvcf/ idx.fmd > qc.tsv
ropebwt3 asmqc-idx --ref-prefix=B73 -t 16 --gvcf gvcf/ --lines lines.txt idx.fmd > qc.tsv
ropebwt3 asmqc-idx --ref-prefix=B73 -t 16 --gvcf gvcf/ idx.fmd Zm-Oh43-REFERENCE-NAM-1-0
# compress + index (htslib is not linked into ropebwt3)
for f in gvcf/*.g.vcf; do bgzip -@4 "$f" && bcftools index "$f.gz"; done
```

**Inputs of `asmqc-idx`.** `idx.fmd` with `idx.fmd.len.gz` (sequence names and lengths) and entry points
for extraction: `idx.fmd.isa` (`ropebwt3 isa`), or `--isa FILE`, or else they are derived from `idx.fmd.ssa`
at start-up. The FMD is memory-mapped (shared by concurrent runs; `--no-mmap` to load it). Sequence names
must be `<taxon>_<label>` (as `ropebwt3 build` on PHG-renamed FASTAs gives; the taxon is the text before
the first `_`, so `--ref-prefix` and listed taxa cannot contain `_`); the reference is the taxon
given by `--ref-prefix`. Each selected assembly and the reference are extracted (parallel 1-Mb chunks) into
memory and passed to exactly the asmqc-fa code, so `asmqc-idx` writes the same QC table, chains, variants
and gVCFs as `asmqc-fa` on the FASTAs the index was built from (byte-identical on the toy test in `make
test` and on six real maize lines). It does not use the `.lift`: the pairwise anchors are rebuilt per line,
which is what makes the output identical to the FASTA route. Assemblies are processed one after another in
one process (the reference anchor table is built once); run several processes on disjoint `--lines` lists to
use more cores.

**Format** (the AnchorWave -> maf-to-gvcf-converter conventions): haploid GT; reference blocks
`REF=<base> ALT=<NON_REF> INFO END=`; SNPs `REF ALT,<NON_REF>`; indels left-aligned, anchored on the
preceding reference base with literal sequence (deletion REF = anchor + deleted bases, ALT = anchor), the
anchor base belonging to the indel record; a replacement is a deletion plus the last deleted base carrying the
inserted sequence (`REF=<base> ALT=<inserted>`); INFO `ASM_Chr`, `ASM_Start`, `ASM_End`, `ASM_Strand`, flag
`INV` for blocks from a chain against the chromosome's main orientation, flag `ASM_NONCONTIG` (below); FORMAT `GT:AD:DP:PL` with constant values; contigs named
after the reference sequences without the `<ref>_` prefix. To genotype a fixed site list (e.g. an existing
panel VCF) from these gVCFs, project each with the merge-gvcfs rule; GRITS has a helper
(`experiments/asm-variants/scripts/asmvar_panel.py project / merge`).

**Assembly coordinates.** `ASM_Start` and `ASM_End` are 1-based positions on the assembly sequence `ASM_Chr`
(forward-strand coordinates of that sequence, whatever the strand): the assembly bases of the first and of the last
base of the record's assembly allele, read along the reference. On `ASM_Strand=+` `ASM_Start <= ASM_End` and the
assembly sequence `ASM_Start..ASM_End` is the allele; on `ASM_Strand=-` `ASM_Start >= ASM_End` and the allele is the
reverse complement of `ASM_End..ASM_Start`. Per record type:

| record | assembly allele | `ASM_Start`, `ASM_End` |
|---|---|---|
| reference block `POS..END` | equal to the reference bases | positions paired with `POS` and with `END` (`END-POS` apart) |
| SNP | `ALT` | both the position of the assembly base |
| insertion `REF=a ALT=a+ins` | anchor + inserted bases | anchor's position; `ASM_Start + len(ins)` (`-` strand: `ASM_Start - len(ins)`) |
| deletion `REF=a+del ALT=a` | the anchor base | both the anchor's position (the deleted bases have none) |
| replacement carrier `REF=<last deleted base> ALT=<inserted>` | the inserted bases | first and last inserted base (the deleted reference base has no assembly position) |

So for every record the assembly sequence `ASM_Start..ASM_End`, in reference orientation, is exactly `ALT` (the
reference bases for a block), and e.g. the sample's own flanks of a SNP are the assembly bases on either side of
`ASM_Start` (reverse-complement them on `-`). These are the maf-to-gvcf-converter conventions. `--gvcf` keeps
4 more bytes per reference base of the chromosome being written for these positions. Positions are VCF `Integer`
(32-bit signed): sequence lengths in a ropebwt3 index are 32-bit, and `asmqc-fa` stops with an error on a FASTA
sequence longer than 2,147,483,647 bp, so every written position fits.

The rule holds wherever the records come from one alignment. It fails for a few records (cassava BGM-2098-hap1 vs
v8: 4,105 of 15.8 M, 0.03%; every SNP record and 99.997% of reference blocks hold) whose calls are themselves not
one alignment. Those that asmqc can detect carry the INFO flag `ASM_NONCONTIG`: `ASM_Start` and `ASM_End` are then
still the assembly positions of the first and last base, but the bases between them are not the allele, so do not
use the span. The cases: (1) where two chains aligned the
same reference stretch, the base states of the later one are kept but the insertions of both are written -- an
insertion can be written twice, or sit between bases that are adjacent in the assembly, and a reference block can
join matches of both chains with an assembly jump inside (`|ASM_End - ASM_Start|` then differs from `END - POS`);
left-aligning an insertion over bases of the other chain keeps the left-aligned call but not its span. These are
flagged, and a `[W::qc_gvcf_emit]` line on stderr counts them per chromosome; (2) anchors carry no strand, so a
k-mer that matches only on the other strand (inverted repeats) can be chained and written as a match on the
chain's strand (not flagged: check such a record against the assembly before trusting its span).

**Limits.** Calls come only from chains on the matching chromosome (same `chrN` label, or bare `N`): a
contig-level assembly with no chromosome names gets no calls; reference sequence placed on another
chromosome, on unplaced scaffolds, or in organelle contigs (Pt/Mt) is left missing; inversions on the same
chromosome are called and flagged `INV`. Gaps between overlapping anchors and bases aligned to N are missing.
Through the index, soft-masking (lower case) is lost (it is not used by the caller anyway). Where an
assembly is diverged or rearranged the caller often reports a replacement (deletion + insertion) where
AnchorWave reports a dense run of mismatches; see the comparison notes in the GRITS
`data/maizegdb88_variants/idxvar/README.md`.

**Cost** (maize, 2.1-Gb B73 vs one assembly): asmqc-fa ~3-5 min and ~8-9 GB at 8-16 threads; asmqc-idx
adds ~1-3 min of extraction per assembly and maps the FMD (10.6 GB for 88 maize assemblies, shared).

## Screening for SNP-run regions

Where an assembly is diverged or rearranged, a forced whole-genome alignment (for example AnchorWave) often
reports a run of near-consecutive SNPs, while this caller reports a deletion, a replacement, or a dense SNP
cluster of its own. `scripts/genic-prescreen/` reads the gVCFs above and writes those places as a BED per
assembly, so calls there can be masked or down-weighted:

```sh
scripts/genic-prescreen/prescreen_from_fasta.sh -r REF.fa -n REF-NAME -l lines.tsv -o OUT -t 16 -j 4 [-g REF.gff3]
```

`lines.tsv` is `name<TAB>fasta`, one assembly per line. Each assembly gets
`OUT/prescreen/<name>.vs-<REF>.flagged.bed` (classes `snp_cluster`, `deletion`, `replacement`), and
`OUT/recurrence.vs-<REF>.bed` counts how many assemblies flag each region. `prescreen_from_index.sh` does the
same from an existing index. On 7 maize assemblies the flags found 93% of AnchorWave's near-consecutive SNP runs
in genes, with about one flagged gene in five actually containing a run; treat a flag as a caution, not as proof.
Options, outputs and the validation are in [scripts/genic-prescreen/README.md](../scripts/genic-prescreen/README.md)
and `VALIDATION.md` beside it.

## Reviewing a batch

```mermaid
flowchart LR
  F[Candidate FASTAs] --> Q[asmqc-fa batch]
  Q --> S[asmqc_summary.py]
  S --> R{Review flags}
  R -->|pass| P[Pass list]
  R -->|fail / fix assembly| X[Excluded or reassembled]
  P --> I[Build the pangenome index<br/>ropebwt3 build ...]
```

1. Run the batch and the summary.
2. Look at **check** lines first. For each flag, the chain file (and the flag's coordinates in
   `summary.json`) says which reference interval went where in the assembly — enough to judge a misjoin
   against known biology or the assembly's own evidence.
3. Look at **note** lines; shared inversions and known hard regions usually pass.
4. Build the index from the lines that pass.

The `summary.json` written by `asmqc_summary.py` contains everything needed for a shared review page (one
row per line, flags with coordinates, per-chromosome numbers); a page with Pass/Fail buttons was built from
it for the 24 NAM founders.

## Comparing with AnchorWave

If AnchorWave/PHG metrics exist for some lines, put them side by side:

```sh
phg calc-vcf-metrics --vcf-dir gvcfs/ -o aw_metrics.tsv
python3 scripts/asmqc_summary.py --qc batch.qc.tsv --chains batch.chains.tsv --anchorwave aw_metrics.tsv ...
python3 scripts/asmqc_vs_anchorwave.py --qc batch.qc.tsv --anchorwave aw_metrics.tsv
```

What to expect (24 NAM founders, details in [asmqc.md](asmqc.md)): mapped, identical, inserted and
deleted bp agree with AnchorWave within a few percent and correlate at r ≥ 0.98; insertion/deletion event
counts are ~0.77×; **SNP counts are lower, at a near-constant ratio** across lines, so lines rank the same.
Only compare against AnchorWave runs on the *same* assembly files — metrics from older runs can differ by
>15% in SNP count by themselves.

## FAQ

**Why does asmqc report fewer SNPs than AnchorWave?** Almost all of the difference is in TE-rich sequence
that is present in the reference but absent at that position in the assembly. AnchorWave aligns such
sequence to whatever is nearby — often a different copy of a related TE, sometimes unrelated sequence — and
reports the differences as SNPs. asmqc reports it as deleted (and the other sequence as inserted). Checked
on Oh43 chr10: for 87% of the AnchorWave SNPs asmqc does not call, the sequence's close (≥ 90%) copy is
elsewhere in the Oh43 genome; only ~2% are genuinely missed. asmqc's count is a "same-position SNPs"
count.

**Is mapped = 99% good?** For maize inbreds against B73, most chromosomes sit at 98–100%. Below 95% is worth
a look; below 90% usually means something structural (see the flags).

**Do I need an index?** No for `asmqc-fa`. `asmqc` needs an existing index's `.lift` and `.len.gz` and gives
structure only (no SNPs).

**Which reference should I use?** The one the pangenome index will use as its coordinate system. The
reference's file name becomes its taxon name; pass `--ref-name` to override. Taxon names cannot contain `_`
(it separates taxon and chromosome): `_` in a file name or in `--ref-name` becomes `-` (`B73_v5` -> `B73-v5`).

**How do I re-run one line?** Run `asmqc-fa` with just that FASTA; results are independent per line (only
the shared-inversion note in the summary depends on the batch).

**Can I make it closer to AnchorWave?** Several approaches were tested (unbanded alignment, repeat-aware
chaining, rescue of replaced segments, soft anchors); none helped meaningfully. They remain available as
off-by-default switches — see [asmqc.md](asmqc.md#experimental-options-off-by-default).
