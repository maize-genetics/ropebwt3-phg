# ropebwt3-phg

A fork of [ropebwt3](https://github.com/lh3/ropebwt3) by Heng Li (MIT licence) for plant pangenomes. Many genome
assemblies of a species go into one compressed FM-index; one of them is the **reference**. On top of the original
commands, the fork adds a compact, memory-mappable map from every assembly to the reference (`lift`, `LIFT\2`),
sequence extraction across any or all founders (`isa`, `extract --to=ALL`), **on-demand multi-sample variant calling
streamed straight to GWAS** (`var`: VCFv4.2, TASSEL HapMap, dosage), **read-free assembly haplotype sharing**
(`hapshare`), fast assembly QC and gVCF calls (`asmqc-fa`, `asmqc-idx`, `asmqc`), and read placement through the
pangenome (`refmap --preset grits`, `chain`). It produces the read matrices used by the GRITS founder-imputation
pipeline. The original code, licence and attribution are kept: see [`LICENSE.txt`](LICENSE.txt), [`NOTICE`](NOTICE)
and [Citation](#cite).

![PHG-Ropewalk Architecture](docs/diagrams/pangenome-architecture.svg)

Start with the [PHG-Ropewalk Cookbook](docs/cookbook.md) for end-to-end recipes, or browse the
[documentation index](docs/README.md).

## Contents

1. [Building an index and the lift file](#1-building-an-index-and-the-lift-file)
2. [Getting things out of an index](#2-getting-things-out-of-an-index): sequence, SNP/indel calls, assembly QC,
   regions of false SNP runs
3. [Read alignment](#3-read-alignment): `refmap` (with paired-end, PS4G/npy and the GRITS options) and `chain`
4. [The original ropebwt3 commands](#original-ropebwt3-commands)
- [Getting started](#start) · [Citation](#cite) · [Limitations](#limit)

## <a name="start"></a>Getting started

```sh
git clone https://github.com/maize-genetics/ropebwt3-phg
cd ropebwt3-phg
make          # needs gcc and zlib; "make omp=0" if the compiler has no OpenMP (sh build-omp.sh for Apple clang + OpenMP)
              # x86-64 and ARM (Apple silicon, aarch64 Linux) both build; on ARM, ksw2 goes through sse2neon
make test     # optional: unit and end-to-end tests

# a tiny pangenome (B73 as reference + other genomes), built and queried end to end
sh docs/examples/run.sh
```

Contigs must be named `<Assembly>_<contig>` (for example `B73_chr1`, `Oh43_chr1`): the text before the first `_` is
the assembly, so assembly names cannot contain `_`. The reference is selected by name prefix (`--ref-prefix=B73`).

A [Claude Code](https://claude.com/claude-code) skill in [`.claude/skills/ropebwt3-phg/`](.claude/skills/ropebwt3-phg/SKILL.md)
walks through building and extending an index, assembly QC, variant calls, `refmap` for GRITS, `extract` and
troubleshooting; its scripts (resumable index build, index check, adding assemblies) are plain bash.

## 1. Building an index and the lift file

An index is four files with one name: `pan.fmd` (the BWT), `pan.fmd.ssa` (sampled suffix array, turns matches into
positions), `pan.fmd.len.gz` (contig names and lengths, in index order) and the lift `pan.k50_s200.lift`
(anchors from every assembly to the reference). `pan.fmd.isa` (optional) speeds up extraction.

```sh
ropebwt3 build -t 16 -do pan.fmd B73_renamed.fa Oh43_renamed.fa Mo17_renamed.fa   # reference first
cat B73_renamed.fa Oh43_renamed.fa Mo17_renamed.fa | seqtk comp | cut -f1,2 | gzip > pan.fmd.len.gz
ropebwt3 ssa -t 16 -s 8 -o pan.fmd.ssa pan.fmd
ropebwt3 lift --ref-prefix=B73 -k 50 -s 200 -t 16 -o pan.k50_s200.lift pan.fmd B73_renamed.fa
ropebwt3 isa pan.fmd
.claude/skills/ropebwt3-phg/scripts/check_index.sh pan.fmd B73 pan.k50_s200.lift
```

- **Build and extend** (`build`, `ssa`, `.len.gz`, adding assemblies with `build -i`, `merge`, `check_index.sh`,
  measured times: about 3 min per cassava assembly and 12-15 min per maize assembly on 16-30 threads):
  [docs/build.md](docs/build.md).
- **The lift** (what an anchor is, `-k 50 -s 200` for read placement, every option, run times):
  [docs/lift.md](docs/lift.md); how it is built internally: [docs/lift-second-ssa.md](docs/lift-second-ssa.md).
- An assembly cannot be removed from an index. Screen candidates first with `asmqc-fa` (section 2).

## 2. Getting things out of an index

| Task | Command | Page |
|---|---|---|
| Sequence of any stretch of any or all genomes, by own coordinates or projected from reference | `isa`, then `extract --to=ALL` | [docs/extract.md](docs/extract.md) |
| **On-demand multi-sample SNPs/deletions streamed to GWAS** (VCFv4.2, TASSEL HapMap, numeric dosage) | `var` | [docs/var.md](docs/var.md) |
| **Read-free assembly haplotype sharing** across windows (compact TSV, `--matrix`, `--npy`) | `hapshare` | [docs/hapshare.md](docs/hapshare.md) |
| Full per-assembly gVCFs (reference blocks, insertions, `INV` flags), from FASTA or index | `asmqc-fa --gvcf`, `asmqc-idx --gvcf` | [docs/variant-calls.md](docs/variant-calls.md) |
| Assembly QC against the reference before indexing (mapped, inverted, other-chromosome and scaffold bp, SNP/indel load) | `asmqc-fa`, then `scripts/asmqc_summary.py`; structure only from a lift: `asmqc` | [docs/asmqc-guide.md](docs/asmqc-guide.md) (user guide), [docs/asmqc.md](docs/asmqc.md) (method, columns, validation) |
| Regions where a forced alignment gives runs of false SNPs | `scripts/genic-prescreen/` | [docs/variant-calls.md](docs/variant-calls.md#the-snp-run-screen), [scripts/genic-prescreen/README.md](scripts/genic-prescreen/README.md) |

```sh
ropebwt3 extract -M --lift=pan.k50_s200.lift --ref-prefix=B73 --to=ALL --include-ref pan.fmd B73_chr1:1000000-1008000 > locus.fa
ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift --fmt=dosage --diploid-inbred --min-maf=0.05 pan.fmd chr1:1000000-5000000 > gwas.dosage.tsv
ropebwt3 hapshare -M --ref-prefix=B73 --lift=pan.k50_s200.lift -w 10000 --matrix pan.fmd chr1:1000000-2000000 > hap.tsv
ropebwt3 asmqc-fa -t 16 --chains batch.chains.tsv --gvcf gvcf/ B73.fa lineA.fa lineB.fa > batch.qc.tsv
ropebwt3 asmqc-idx --ref-prefix=B73 -t 16 --gvcf gvcf/ pan.fmd Oh43 Mo17 > qc.tsv
python3 scripts/asmqc_summary.py --qc batch.qc.tsv --chains batch.chains.tsv --out-tsv batch.summary.tsv
```

`asmqc-fa` takes about 2-3 minutes and 7.5 GB per maize assembly at 24 threads, against 1.5-2 hours and about
280 GB for AnchorWave; its SNP counts are about 0.72 times AnchorWave's, almost all of the difference being TE
sequence that it calls deleted ([docs/asmqc.md](docs/asmqc.md#agreement-with-anchorwave)).

## 3. Read alignment

**`refmap`** places each read on the reference, including reads found only in other assemblies (translated
through the lift), and writes the read-by-founder matrices for GRITS (`--npy`, `--ps4g`). The full page, with
every option, paired-end mode, the GRITS option set, speed and accuracy: [docs/refmap.md](docs/refmap.md). A
plain-language summary of the GRITS options: [docs/grits-overview.md](docs/grits-overview.md); a walk-through
with a toy pangenome: [docs/refmap.md](docs/refmap.md#walk-through-a-toy-pangenome).

```sh
# general use
ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 --lift=pan.k50_s200.lift -t 16 pan.fmd reads.fq.gz > reads.tsv

# GRITS (single --preset=grits flag applies the validated 14-option bundle; later flags override)
ropebwt3 refmap -M --ref-prefix=B73 --lift=pan.k50_s200.lift --preset=grits -t 16 \
  --ps4g=raw.ps4g --npy=raw.npy --no-tsv pan.fmd reads.fq.gz 2> raw.log
```

- Each read is `EXACT` (in the reference), `PLACED` (only in other assemblies, translated through the lift),
  `MULTI` (repeat), `FILTERED` (rejected by an optional filter) or `UNPLACED`; only EXACT and PLACED reads go into
  the matrices.
- **Do not leave out the GRITS options.** On simulated grape amplicon samples, GRITS called 97.0% of haplotypes
  correctly with them and 46.5% with refmap defaults; the three projection options alone account for most of it
  ([docs/refmap.md](docs/refmap.md#grits)).
- Speed (shared 64-core server, 16 threads): about 17 s per million simulated maize reads on a 25-assembly index
  and 31 s on an 88-assembly index (29 GB memory) ([docs/refmap-speed.md](docs/refmap-speed.md)).
- Paired reads: add `--paired` and give `R1.fq R2.fq`; each pair adds one event to the matrices
  ([docs/refmap.md](docs/refmap.md#paired-end-reads---paired)).

**`chain`** is for RNA-seq: it chains a read's exact matches across splice junctions, keeps the founders that
carry every segment, and with `--lift` places reads from sequence absent from the reference at the nearest
breakpoint. Same `--ps4g` / `--npy` outputs: [docs/chain.md](docs/chain.md).

```sh
ropebwt3 chain --ref-prefix=B73 --lift=pan.k50_s200.lift -l 31 -t 16 pan.fmd rnaseq.fq.gz > reads.tsv
```

Deprecated `refmap` modes (`--walk`, `--kmer`) are listed in [docs/refmap.md](docs/refmap.md#deprecated) only so
that old scripts can be migrated.

## <a name="original-ropebwt3-commands"></a>4. The original ropebwt3 commands

This fork keeps every command of the original ropebwt3 (`build`, `merge`, `ssa`, `plain2fmd`, `mem`, `sw`,
`hapdiv`, `suffix`, `kount`, `get`, `stat`, `fa2line`, `fa2kmer`, `version`). The text below is Heng Li's original
README (upstream commit `5afa1e5`), reproduced unchanged except for headings and two notes marked **Fork note**.
Every option of these commands is listed in [docs/original-commands.md](docs/original-commands.md), which also
describes the fork's paired-end mode for `mem` and `sw` (`--paired`).

### Getting started (original examples)

```sh

# Toy examples
echo -e 'AGG\nAGC' | ./ropebwt3 build -LR -
echo TGAACTCTACACAACATATTTTGTCACCAAG | ./ropebwt3 build -Ldo idx.fmd -
echo ACTCTACACAAgATATTTTGTCA | ./ropebwt3 mem -Ll10 idx.fmd -

# Download the prebuilt FM-index for 152 M. tuberculosis genomes
wget -O- https://openhgl.s3.us-east-1.amazonaws.com/misc/mtb/mtb152.tar.gz | tar -zxf -

# Count super-maximal exact matches (no contig positions)
echo ACCTACAACACCGGTGGCTACAACGTGG  | ./ropebwt3 mem -L mtb152.fmd -
# Local alignment
echo ACCTACAACACCGGTaGGCTACAACGTGG | ./ropebwt3 sw -Lm20 mtb152.fmd -
# Retrieve R15311, the 46th genome in the collection. 90=(46-1)*2
./ropebwt3 get mtb152.fmd 90 > R15311.fa

# Download the index of 579 human long-read assemblies
wget https://openhgl.s3.us-east-1.amazonaws.com/human/human579/human579.fmd
wget https://openhgl.s3.us-east-1.amazonaws.com/human/human579/human579.fmd.ssa
wget https://openhgl.s3.us-east-1.amazonaws.com/human/human579/human579.fmd.len.gz

# Find C4 alleles (the query is on the exon 26 of C4A)
echo CCAGGACCCCTGTCCAGTGTTAGACAGGAGCATGCAG | ./ropebwt3 sw -eN200 -Lm10 human579.fmd -
```

### <a name="intro"></a>Introduction

Ropebwt3 constructs the FM-index of a large DNA sequence set and searches for
matches against the FM-index. It is optimized for highly redundant sequence
sets such as a pangenome or sequence reads at high coverage. Ropebwt3 can
losslessly compress 7.3Tb of common bacterial genomes into a 30GB run-length
encoded BWT file and report supermaximal exact matches (SMEMs) or local
alignments with mismatches and gaps.

Prebuilt ropebwt3 indices can be downloaded [from Zenodo][zenodo] or [at AWS][aws].


### <a name="use"></a>Usage

A full ropebwt3 index consists of three files:

* `<base>.fmd`: run-length encoded BWT that supports the rank operation. It is
  generated by the `build` command. By default, the $i$-th sequence in the input
  is the $2i$-th sequence in the BWT and its reverse complement is the
  $(2i+1)$-th sequence. Some commands assume such ordering.

* `<base>.fmd.ssa`: sampled suffix array, generated by the `ssa` command (`SSA\2`, 8-byte aligned for shared `mmap` via `-M`; reads legacy `SSA\1` too). Required for any command that reports positions (`sw` PAF, `mem -p`, `refmap`, `chain`, `lift`, `isa`, `extract`, `var`, `hapshare`, `asmqc-idx`).

* `<base>.fmd.len.gz`: list of sequence names and lengths. It is generated
  with third-party tools/scripts, for example, with `seqtk comp input.fa | cut
  -f1,2 | gzip`. This file is needed for reporting sequence names and lengths
  in the PAF output.


> **Fork note.** In this fork the `.ssa` and `.len.gz` are needed whenever positions are reported: `sw` PAF output,
> `mem -p`, and `refmap`, `chain`, `lift`, `isa`, `extract` and `asmqc-idx`.

#### <a name="mem"></a>Finding maximal exact matches

A maximal exact match (MEM) is an exact alignment between the index and a query
that cannot be extended in either direction. A super MEM (SMEM) is a MEM that
is not contained in any other MEM on the query sequence. You can find the SMEMs
with
```sh
ropebwt3 mem -t4 -l31 bwt.fmd query.fa > matches.bed
```
In the output, the first three columns give the query sequence name, start and
end of a match and the fourth column gives the number of hits. Option `-l`
specifies the minimum SMEM length. A larger value helps performance.
This command does not output positions of SMEMs by default.
You can use option `-p` to get the positions of a subset of SMEMs.
In addition, you can use `--gap` to obtain regions not covered by long SMEMs or
`--cov` to get the total length of regions covered by long SMEMs.

#### <a name="bwasw"></a>Local alignment

Ropebwt3 implements a revised [BWA-SW algorithm][bwasw] to align query
sequences against an FM-index:
```sh
ropebwt3 sw -t4 -N25 -k11 bwt.fmd query.fa > aln.paf
```
Option `-N` effectively sets the bandwidth during alignment. A larger value
improves alignment accuracy at the cost of performance. Option `-k` initiates
alignments with an exact match.

Given a complete ropebwt3 index with sampled suffix array and sequence names,
the `sw` command outputs standard PAF but it only outputs one hit per query
even if there are multiple equally best hits. The number of hits in BWT is
written to the `rh` tag.

**Local alignment is tens of times slower than finding SMEMs.** It is not designed
for aligning high-throughput sequence reads.

#### <a name="e2e"></a>Haplotype diversity with end-to-end alignment

With option `-e`, the `sw` command aligns the query sequence from end to end.
In this mode, ropebwt3 may output multiple suboptimal end-to-end hits.
This provides a way to retrieve similar haplotypes from the index.

The `hapdiv` command applies this algorithm to 101-mers in a query sequence and
outputs 1) query name, 2) query start, 3) query end, 4) number of distinct
alleles the 101-mer matches, 5) maximum edit distance observed,
6) number of haplotypes with perfectly matching the 101-mer,
7-11) number of haplotypes with edit distance 1-5 from the 101-mer,
and 12) with distance 6 or higher.

#### <a name="build"></a>Indexing

Ropebwt3 implements two algorithms for BWT construction. Although both
algorithms work for general sequences, you need to choose an algorithm based on
the input date types for the best performance.

```sh
# If not sure, use the general command line
ropebwt3 build -t24 -bo bwt.fmr file1.fa file2.fa filen.fa
# You can also append another file to an existing index
ropebwt3 build -t24 -i bwt-old.fmr -bo bwt-new.fmr filex.fa
# If each file is small, concatenate them together
cat file1.fa file2.fa filen.fa | ropebwt3 build -t24 -m2g -bo bwt.fmr -
# For short reads, use the old ropebwt2 algorithm and optionally apply RCLO (option -r)
ropebwt3 build -r -bo bwt.fmr reads.fq.gz
# use grlBWT, which may be faster but uses working disk space
ropebwt3 fa2line genome1.fa genome2.fa genomen.fa > all.txt
grlbwt-cli all.txt -t 32 -T . -o bwt.grl
grl2plain bwt.rl_bwt bwt.txt
ropebwt3 plain2fmd -o bwt.fmd bwt.txt
```

These command lines construct a BWT for both strands of the input sequences.
You can skip the reverse strand by adding option `-R`.
If you provide multiple files on a `build` command line, ropebwt3 internally
will run `build` on each input file and then incrementally merge each
individual BWT to the final BWT.

After BWT construction, you will probably want to generate sampled suffix array
with:
```sh
ropebwt3 ssa -o index.fmd.ssa -s8 -t32 index.fmd
```
This stores one suffix array value per $`2^8`$ positions. The size of the
output file is roughly $`64\cdot(n/2^s+m)`$, where $n$ is the number of symbols
in the BWT and $m$ is the number of sequences. Furthermore, if you want to get
the contig names with `sw`, you need to prepare another file:
```sh
cat input*.fa.gz | seqtk comp | cut -f1,2 | gzip > index.fmd.len.gz
```
If the BWT is built from multiple files, make sure the order in `cat` is
the same as the order used for BWT construction.

#### <a name="format"></a>Binary BWT file formats

Ropebwt3 uses two binary formats to store run-length encoded BWTs: the ropebwt2
FMR format and the fermi FMD format. The FMR format is dynamic in that you can
add new sequences or merge BWTs to an existing FMR file. The same BWT does not
necessarily lead to the same FMR. The FMD format is simpler in structure,
faster to load, smaller in memory and can be memory-mapped. The two formats can
often be used interchangeably in ropebwt3, but it is recommended to use FMR for BWT
construction and FMD for sequence search. You can explicitly convert
between the two formats with:
```sh
ropebwt3 build -i in.fmd -bo out.fmr  # from static to dynamic format
ropebwt3 build -i in.fmr -do out.fmd  # from dynamic to static format
```
> **Fork note.** For pangenomes of assemblies, the step-by-step build used here (naming, adding assemblies,
> checking, measured times) is in [docs/build.md](docs/build.md).

<!--
## <a name="dev"></a>For Developers

You can encode and decode a FMD file with [rld0.h](rld0.h) and
[rld0.c](rld0.c). The two-file library also supports the rank() operator. Here
is a small program to convert FMD to plain text:
```c
// compile with "gcc -O3 rld0.c this.c"; run with "./a.out idx.fmd > out.txt"
#include <stdio.h>
#include "rld0.h"
int main(int argc, char *argv[]) {
  if (argc < 2) return 1;
  rld_t *e = rld_restore(argv[1]);
  rlditr_t ei; // iterator
  rld_itr_init(e, &ei, 0);
  int c;
  int64_t i, l;
  while ((l = rld_dec(e, &ei, &c, 0)) > 0)
    for (i = 0; i < l; ++i) putchar("\nACGTN"[c]);
  rld_destroy(e);
  return 0;
}
```
and to count a string in an FMD file:
```c
// compile with "gcc -O3 rld0.c this.c"; run with "./a.out idx.fmd AGCATAG"
#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include "rld0.h"
int main(int argc, char *argv[]) {
  if (argc < 3) return 1;
  rld_t *e = rld_restore(argv[1]);
  uint64_t k = 0, l = e->cnt[6], ok[6], ol[6];
  const char *s = argv[2];
  int i, len = strlen(s);
  for (i = len - 1; i >= 0; --i) { // backward search
    int c = s[i];
    c = c=='A'?1:c=='C'?2:c=='G'?3:c=='T'?4:5;
    rld_rank2a(e, k, l, ok, ol);
    k = e->cnt[c] + ok[c];
    l = e->cnt[c] + ol[c];
    if (k == l) break;
  }
  printf("%ld\n", (long)(l - k));
  rld_destroy(e);
  return 0;
}
```
-->

## <a name="cite"></a>Citation

Ropebwt3 is described in

> Li (2024) BWT construction and search at the terabase scale, *Bioinformatics*, **40**:btae717.
> DOI:[10.1093/bioinformatics/btae717](https://doi.org/10.1093/bioinformatics/btae717)

## <a name="limit"></a>Limitations

* High-copy repeat `locate` remains the dominant cost of `refmap` (55–70% of runtime), though joint copy walking
  (`SSA\2`) and `-M` shared memory mapping have cut both CPU time and per-process RAM substantially. See
  [docs/refmap-speed.md](docs/refmap-speed.md).

[grlbwt]: https://github.com/ddiazdom/grlBWT
[movi]: https://github.com/mohsenzakeri/Movi
[bigbwt]: https://gitlab.com/manzai/Big-BWT
[fm2]: https://github.com/lh3/fermi2
[rb2]: https://github.com/lh3/ropebwt2
[zenodo]: https://zenodo.org/records/11533210
[rb2-paper]: https://academic.oup.com/bioinformatics/article/30/22/3274/2391324
[fm-paper]: https://academic.oup.com/bioinformatics/article/28/14/1838/218887
[atb02]: https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/0.2/
[bwasw]: https://pubmed.ncbi.nlm.nih.gov/20080505/
[aws]: https://openhgl.s3.us-east-1.amazonaws.com/index.html
