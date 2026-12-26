# Placing reads on a reference through a pangenome: `refmap`

`refmap` reports where each read sits on a designated **reference** genome (for example B73) of a pangenome index,
and which assemblies carry it. It also places reads that are **absent from the reference** (for example from an
insertion in another line): the read is found in the assemblies that carry it, and its position is translated to
the reference through the lift file. Plain `mem` and `sw` cannot do this, because every match of such a read lies
in the other genomes.

For GRITS founder imputation, `refmap` writes the read-by-founder matrices the model reads (`--npy`, `--ps4g`). A
small runnable example with a toy pangenome is in [Walk-through](#walk-through-a-toy-pangenome); the plain-language
summary of the GRITS options is [grits-overview.md](grits-overview.md).

Contents: [Quick start](#quick-start) · [Walk-through](#walk-through-a-toy-pangenome) · [How a read is placed](#how-a-read-is-placed) ·
[Per-read table](#the-per-read-table-standard-output) · [PS4G and npy](#ps4g-and-npy-output) ·
[Paired-end](#paired-end-reads---paired) · [GRITS](#grits) · [Speed](#speed-and-memory) ·
[Accuracy](#accuracy) · [All options](#all-options) · [Deprecated](#deprecated)

![refmap --preset grits pipeline](diagrams/refmap-grits-pipeline.svg)

> **New flags & scale upgrades:**
> - `--preset=grits` applies the full validated GRITS option bundle in one flag (subsequent flags override).
> - `--header` prints a matching tab-separated column header line reflecting all active flags.
> - `--paf` emits standard 12-column PAF for `EXACT` and `PLACED` reads.
> - `-M` now memory-maps `.fmd`, `.ssa` (`SSA\2`), and `.lift` (`LIFT\2`), sharing pages across processes.
> - `max_locate` and `ed_max_loc` auto-scale to `>= 2 * #taxa`, and PS4G uses online hash aggregation with 64-bit offsets and no 256-gamete cap.

## Quick start

```sh
# the index needs pan.fmd.ssa and pan.fmd.len.gz beside pan.fmd (build.md), and a lift (lift.md)
ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 --lift=pan.k50_s200.lift -t 16 \
  --ps4g=sample.ps4g --npy=sample.npy pan.fmd reads.fq.gz > sample.tsv 2> sample.log
```

- `--ref-prefix` and `--lift` are required (the old flank walk, `--walk`, is deprecated).
- Reads: FASTA or FASTQ, gzipped or not; several files are read one after another. For read pairs see
  [Paired-end](#paired-end-reads---paired).
- `--max-occ=-1` drops reads occurring more often than there are assemblies (repeats); it is the most effective
  precision setting. The log says `auto --max-occ = N (distinct taxa)`.
- The log also says `X of Y sequences marked as reference`: X should be the reference's contig count.
- At the end the log gives the read counts: `rows by status: N EXACT, N PLACED, N MULTI, N FILTERED, N UNPLACED,
  N ONE_SIDE` (also with `--no-tsv`).
- Only need the matrices? Add `--no-tsv` and drop `> sample.tsv` (see [Speed](#speed-and-memory)).

## Walk-through: a toy pangenome

[`docs/examples/`](examples/) holds a tiny pangenome where the truth is known. From the repository root, after
`make`:

```sh
sh docs/examples/run.sh
```

**Inputs.** [`pangenome.fa`](examples/pangenome.fa) has seven sequences: the reference `B73_chr1` (= flank `A` +
flank `B`, 600 bp) and six carriers (`Mo17_chr1`, `CML247_chr1`, `Ki3_chr1`, `Oh43_chr1`, `Tx303_chr1`,
`B97_chr1`), each = `A` + a 500 bp insertion + `B`. `Ki3_chr1` has a SNP inside the insertion.
[`queries.fa`](examples/queries.fa) has five queries:

| Query | What it is |
|---|---|
| `ins_query` | 150 bp from the middle of the insertion; absent from the reference |
| `ins_query_rc` | its reverse complement |
| `ref_query` | spans the `A`\|`B` junction; present in the reference (positions 250-400) |
| `ins_query_1snp` | `ins_query` with one mismatch (no end-to-end match in any carrier) |
| `unrelated` | random sequence, in no genome |

The truth: the insertion sits at the `A`|`B` junction, reference coordinate 300, and is 500 bp long.

**What the script runs:**

```sh
ropebwt3 build -d -o docs/examples/pangenome.fmd docs/examples/pangenome.fa         # 1. BWT
ropebwt3 ssa -s8 -o docs/examples/pangenome.fmd.ssa docs/examples/pangenome.fmd      # 2. suffix array
seqtk comp docs/examples/pangenome.fa | cut -f1,2 | gzip > docs/examples/pangenome.fmd.len.gz   # 3. names (the script uses awk)
# 4. the lift; the toy needs a small k and stride (real genomes: see lift.md)
ropebwt3 lift --ref-prefix=B73 -k 31 -s 10 -o docs/examples/pangenome.lift docs/examples/pangenome.fmd docs/examples/pangenome.fa
ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 --lift docs/examples/pangenome.lift docs/examples/pangenome.fmd docs/examples/queries.fa
# 5. DEPRECATED, for comparison only: the old flank walk
ropebwt3 refmap --ref-prefix=B73 --walk docs/examples/pangenome.fmd docs/examples/queries.fa
```

**Output of step 4 (`--lift`)**, carrier lists shortened:

```
ins_query       150  PLACED    6  Mo17_chr1:+,CML247_chr1:+,...  B73_chr1  +  500  500  0    0
ins_query_rc    150  PLACED    6  Mo17_chr1:-,CML247_chr1:-,...  B73_chr1  +  500  500  0    0
ref_query       150  EXACT     0  .                              B73_chr1  +  250  400  150  0
ins_query_1snp  150  PLACED    6  Mo17_chr1:+,CML247_chr1:+,...  B73_chr1  +  500  500  0    0
unrelated       120  UNPLACED  0  .                              .         .  .    .    .    .
```

**Output of step 5 (`--walk`)**, which on a toy this small shows the breakpoint exactly:

```
ins_query       150  PLACED    6  Mo17_chr1:+,CML247_chr1:+,...  B73_chr1  +  300  300  0    500
ins_query_rc    150  PLACED    6  Mo17_chr1:-,CML247_chr1:-,...  B73_chr1  -  300  300  0    500
ref_query       150  EXACT     0  .                              B73_chr1  +  250  400  150  0
ins_query_1snp  150  PLACED    6  Mo17_chr1:+,CML247_chr1:+,...  B73_chr1  +  300  300  0    575
unrelated       120  UNPLACED  0  .                              .         .  .    .    .    .
```

How to read it:

- **`ins_query`** is absent from B73 but found in all six carriers, so it is `PLACED`. The walk puts it at the
  junction (300) with `span` 0 (a clean insertion point) and `insSize` 500 (the true insertion length). The lift
  gives one approximate coordinate (`cL = cR`, `insSize` 0): it is built for whole genomes, and on 1,100 bp its
  window is far larger than the sequences, so treat the toy's lift result as illustrative only.
- **`ins_query_rc`** gives the same locus; coordinates are strand-aware.
- **`ref_query`** is in the reference: `EXACT`, with its own coordinates 250-400.
- **`ins_query_1snp`** matches no carrier end to end, yet is placed through its longest exact core. Its
  `insSize` (575 in the walk) is then approximate; the location is right.
- **`unrelated`** is in no genome: `UNPLACED`.

The full captured output, with a column legend and the walk's other modes, is in
[`examples/refmap.out`](examples/refmap.out).

## How a read is placed

1. The whole read is searched in the index. If it has no exact match anywhere (for example one sequencing error),
   its longest exact piece of at least `-l` bp (default 31) is used instead.
2. Up to `--max-locate` copies (256) are located. A read with more than `--max-occ` copies is `MULTI`.
3. If a copy is in the reference, the read is `EXACT` at that position. Otherwise each assembly copy is projected
   to the reference through the lift, and the read is `PLACED` at the consensus of the projections. With no
   confident projection it is `UNPLACED`.
4. Optional read filters can reject the read (`FILTERED`).

| Status | Meaning |
|---|---|
| `EXACT` | the read (or its longest exact piece) occurs in the reference; cL/cR are its position. A read whose reference copy is not among the `--max-locate` sampled copies is called PLACED instead |
| `PLACED` | the read occurs only in other assemblies (or its reference copy was not sampled); its position is translated through the lift |
| `MULTI` | occurs more than `--max-occ` times (a repeat); deliberately not placed |
| `FILTERED` | rejected by one of the optional read filters |
| `UNPLACED` | nothing of at least `-l` bp is in any assembly, or the lift gave no confident position |
| `ONE_SIDE` | only with the deprecated `--walk` |

Only `EXACT` and `PLACED` reads contribute to `--ps4g`, `--npy` and `--ps4g-per-read`. A query that matches a
carrier only partially is placed via its longest exact core; its reported inserted size is then approximate.

**Hit order.** A read's located copies are ordered by (sequence, position) in the index. refmap breaks ties by this
order (the first reference copy of an EXACT read, the copy kept per assembly sequence, the order of the carrier
list), so the output does not depend on how densely the suffix array was sampled (`ssa -s`).
`--original-hit-order` restores the older order (which did depend on the sampling) and reproduces outputs made
before December 2026 byte for byte. Between the two orders 0.02-0.24% of reads change status (almost all
FILTERED <-> PLACED) and carrier sets never change; details in [refmap-speed.md](refmap-speed.md).

## The per-read table (standard output)

One tab-separated line per read, no header (unless `--no-tsv`):

| # | Column | Meaning |
|---|---|---|
| 1 | name | read name |
| 2 | qlen | read length |
| 3 | status | see above |
| 4 | nCarrier | number of carrier assemblies seen |
| 5 | carriers | those assemblies with strand, or `.` |
| 6 | refName | reference contig, full name (e.g. `B73_chr1`), or `.` |
| 7 | strand | `+` / `-` on the reference |
| 8-9 | cL, cR | reference coordinates bracketing the read (EXACT: its start and end; PLACED: the projected point, often cL = cR; walk: the left and right breakpoints) |
| 10 | span | cR − cL (0 = a clean insertion point) |
| 11 | insSize | implied inserted size in the carriers |

Extra trailing columns, in the order the options add them: `--report-occ` (the pangenome-wide FM-index occurrence
count, a copy-number signal), `--paired` (pair class), `--err-stats` (events, reference span, filter reason; plus
`match_frac` in edit mode), `--err-cigar` (extended CIGAR), `--filter-stats` (core_len, n_proj, n_chr_agree,
spread, n_ref_hits, a_proj, a_agree, filter reason).

**Microhomology.** With real sequence the inserted bases often share a few bases with the flanks, so `cL` and
`cR` can differ by a few bp. That reflects real breakpoint ambiguity, not an error.

**`--report-occ` (copy number).** The extra column is the exact number of places the read's sequence occurs in the
whole pangenome (reference plus every assembly), before any `--max-occ` or carrier cap. It is the same FM-index
interval size that drives the `MULTI` cutoff. It is pangenome-wide, not per genome: a locus conserved in many
founders reports a larger count. A single-copy locus present in one assembly reports 1, and an inverted or
palindromic repeat reports more, which is real signal. For `MULTI` rows it is the count that caused the rejection;
in `--kmer` mode it is always 0.

```
$ ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 --lift=pan.lift --report-occ pan.fmd reads.fq
read_a  151  PLACED  11   Oh43_chr2:+,CML52_chr2:+,...  B73_chr2  +  207852601  207852601  0    0  11
read_b  151  EXACT   0    .                             B73_chr7  +  143503881  143504032  151  0  6
read_c  151  MULTI   0    .                             .         .  .          .          .    .  91
```

## PS4G and npy output

| Option | File(s) | Content |
|---|---|---|
| `--ps4g=F` | `F` | PS4G v2.0: a header with each assembly ("gamete"), its index and read count, then `gameteSet refContig refPosBinned count` rows (reads supporting that set of assemblies in that bin) |
| `--ps4g-per-read=F` | `F` | `readName refContig refPos gameteSet`, one row per EXACT/PLACED read |
| `--npy=F` | `F`, `F.bins.tsv`, `F.gametes.tsv` | dense int32 array, one row per (bin, set of assemblies): a read count per assembly plus two label columns; `bins.tsv` gives each row's contig and bin, `gametes.tsv` the column order |
| `--anchor-dist-npy` (with `--npy`, `--lift`) | adds `F.layout.tsv` | widens each row from (n+2) to (3n+2) columns, see below |
| `--label-bed=F` | | fills the two label columns from a BED of known founders (`chrom start end sampleA [sampleB]`), for training on simulated reads |

- `refContig` drops the assembly prefix (`B73_chr1` -> `chr1`); `refPosBinned` = position / `--bin-size` (256).
  `--npy-binary` writes presence (1) instead of read counts.
- Assemblies are numbered in **sorted name order**, not index order: map columns through `gametes.tsv` or the
  PS4G header.
- **`--anchor-dist-npy`** adds, per founder, a **ternary read-sharing** state (`1` = match, `0` = diverged,
  `-1` = deletion relative to the reference) and the **distance to that founder's nearest lift anchor** in bp
  (`-1` = no anchor on this reference sequence), before the two label columns. A non-matching founder within
  `--anchor-dist-thresh` bp (2000) of an anchor is diverged, farther is a deletion. The reference's own column
  always has distance 0, so it is never a deletion. `F.layout.tsv` records the exact column ranges.

**Gametes.** Every sequence belongs to a *gamete*: the name up to the first `_` (`B73_chr1` -> `B73`), the same rule
used for the `--max-occ=-1` count. Gametes are numbered 0..N-1 in sorted name order, so indices are stable across
runs on the same index; the table is the `#gamete` block of the PS4G file and `<npy>.gametes.tsv`.

**Which gametes a read supports.** An EXACT read is reported at one reference position, but every assembly whose
sequence contains the read (the reference included) is recorded as a gamete at that position. A PLACED read
contributes its carriers. So the model sees all haplotypes consistent with a read, not only the first one found.

**PS4G.** [PS4G v2.0](https://github.com/maize-genetics/phg_v2/blob/main/docs/ps4g_specifications.md): the
`#gamete` table (name, index, total supporting reads), then one `gameteSet refContig refPosBinned count` row per
distinct set of gametes seen in a bin. `refContig` is the contig part of the reference name (`B73_chr1` -> `chr1`),
split at the first `_`, so `--ref-prefix=B73` and `--ref-prefix=B73_` give the same `chr1`. This lets `refmap`
feed the PHG imputation pipeline directly instead of going through `mem` -> BED -> `phg convert-bed-to-ps4g`.

**npy.** A standard `.npy` v1.0 file (`numpy.load`, no other dependency) of int32, shape `(rows, gametes + 2)`
(`3·gametes + 2` with `--anchor-dist-npy`). **A row is one PS4G data row**, one `(contig, bin, gameteSet)`
observation, not one row per bin. Two gamete sets seen in the same bin get two rows; they are never summed, because
that would lose which gametes were supported by the same reads. Column *g* is filled only for gametes in the row's
set: the read count, or 1 with `--npy-binary`. The last two columns are the diploid training labels (gamete index
of each parent copy, -1 if unlabelled). `<npy>.bins.tsv` gives `row contig bin` (bin start = bin · `--bin-size`; a
`(contig, bin)` pair can repeat), `<npy>.gametes.tsv` gives `gameteIndex sampleName`.

**Training labels (`--label-bed`).** A BED with sample names as label columns: `chrom start end sampleA [sampleB]`.
`chrom` matches the stripped reference contig name (as in the PS4G/npy output) or, failing that, a full sequence
name. One label column means homozygous (both label columns get the same index); a second gives the other parent.
Bins whose start falls in no region get -1 in both columns and are for inference, not training.

```
# labels.bed
chr1   0          20000000   B73  Oh43
chr1   20000000   40000000   B97
```

### Bounding the sample size (`--target-hits`)

`--target-hits=NUM` stops reading once `refmap` has written NUM PLACED or EXACT records (the only ones the matrices
use), so a training sample does not need the whole read set. Records of other statuses seen before the cutoff are
still reported. The output has **at least** NUM such records and usually more: reading, placing and writing run as
overlapping batches, so a batch or two can already be committed before the count is seen. With the default `-K`
(100 Mb of bases per batch) the overshoot is a few batches: on the 25-founder maize index with 16 M reads,
`--target-hits=1000000 -t 20` stopped at 1,889,145 PLACED + EXACT records. A smaller `-K` gives a tighter bound at
some cost in speed. If the input runs out first, `refmap` finishes normally (exit 0) and prints `WARNING:
--target-hits=NUM requested but the input was exhausted after only M PLACED/EXACT records`. The count is cumulative
over several input files.

## Paired-end reads (`--paired`)

`refmap --paired` reads mate pairs from two files (`R1.fq R2.fq`) or one interleaved file. Mate names must match up
to a trailing `/1` or `/2`. Each mate is placed as in single-end mode; then the pair is classified and the class is
appended to both mates' rows:

| class | meaning | PS4G/npy |
|---|---|---|
| `CONC` | both mates placed on one contig within `max_ins + --pe-slack` | one event, at the anchor mate |
| `RESC` / `MOVED` | discordant, but a PLACED mate has a lift projection near the other mate; the `MOVED` mate is re-placed there | one event |
| `SOLO` | only one mate placed | one event, with the placed mate's founder set |
| `DISC` | discordant, not rescuable | each mate is its own event, as in single-end mode |
| `NONE` | neither mate placed | none |

- The **anchor mate** is the better-placed mate (EXACT beats PLACED; on a tie, mate 1). A pair event's founder set
  is the intersection of the two mates' sets (the founders carrying the whole fragment), or the anchor mate's set
  if they share none.
- A `MOVED` mate keeps only the founders whose own copy projected within `--pe-near-win` (100 kb) of its mate, so a
  TE or paralog copy elsewhere does not count. This is a founder-set tolerance, not the mate gap: pairing and rescue
  use max insert + `--pe-slack` (2000 bp, the lift-projection error scale). With `--pe-near-win` set to that gap
  (about 2.7 kb), simulated maize lost 0.65 pp of per-fragment recall vs single-end, against 0.19 pp at 100 kb.
- `max_ins` comes from a per-batch estimate over EXACT/EXACT pairs, or from `--pe-isize=MEAN,SD`
  (`max_ins = MEAN + 4·SD`). An EXACT mate's other reference copies count as alternative positions, so pairing
  also picks the right copy of a duplicated sequence.
- `--pe-trust-exact` moves the PLACED mate of an unrescuable EXACT + PLACED pair onto the EXACT mate;
  `--pe-drop-disc` filters discordant pairs instead of keeping them as two events. The PS4G/npy layout is unchanged.
- **`-p` has no effect on `refmap`; `--max-locate` [256] sets how many copies are located.** It only matters when
  `--max-occ` lets through reads with more copies than that (`--max-occ=0`, the default, or a large value). With
  `--max-occ=-1`, every read with more copies is MULTI first and `--max-locate` changes nothing (on simulated maize
  pairs, `--max-locate=1024` gave output byte-identical to 256).

```sh
ropebwt3 refmap --ref-prefix=B73 --lift=pan.k50_s200.lift --max-occ=-1 --paired --ps4g=pe.ps4g --npy=pe.npy \
  pan.fmd R1.fq.gz R2.fq.gz > pe.tsv
```

For GRITS, paired input helped in-panel hybrids but did not improve the model on genomes outside the panel, so the
GRITS pipeline uses single-end mode ([grits-overview.md](grits-overview.md)). Measurements: [paired-end/PLAN.md](paired-end/PLAN.md).

## GRITS

The alignment step of GRITS is one `refmap` run over an index of the founder assemblies with a `-k 50 -s 200` lift
([lift.md](lift.md)). For the model to see the input it was trained on, take the command from the GRITS repository's
run guide; the set it uses is:

```sh
ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 -l 19 --lift=pan.k50_s200.lift -t 16 \
  --ps4g=raw.ps4g --npy=raw.npy --anchor-dist-npy --anchor-dist-thresh=2000 \
  --lift-local-win=20000 --lift-chain-nb=3 --lift-chain-interp \
  --placed-min-chr-agree=1 --exact-min-asm-agree=1 --exact-max-ref-hits=1 \
  --placed-max-spread=1000000 --min-core-len=100 \
  --err-noclip --err-max-events=1 \
  --no-tsv pan.fmd reads.fq.gz 2> raw.log
```

Every group is off by default; leaving a group out restores the earlier behaviour.

| Group | Options | What it does |
|---|---|---|
| Base placement and model input | `--max-occ=-1 -l 19`, `--ps4g`, `--npy`, `--anchor-dist-npy --anchor-dist-thresh=2000` | drop repeats; 19 bp minimum exact piece; the matrices with the ternary and anchor-distance blocks |
| More precise projection ("PLACED fix") | `--lift-local-win=20000 --lift-chain-nb=3 --lift-chain-interp` | project a PLACED read through the nearest flanking anchors that are collinear with their neighbours (stray anchors dropped) and interpolate across indels between them, instead of a ±500 kb median |
| Read filters ("preset E") | `--placed-min-chr-agree=1 --exact-min-asm-agree=1 --exact-max-ref-hits=1 --placed-max-spread=1000000 --min-core-len=100` | FILTER reads whose PLACED projections disagree on the chromosome or spread over 1 Mb, EXACT reads with more than one reference copy or whose assembly copies project elsewhere (more than 100 kb), and reads whose exact core is under 100 bp |
| Edit filter | `--err-noclip --err-max-events=1` | extend the read from its exact core against one carrier with no free read ends, keep reads within 1 edit |
| Speed | `--no-tsv` | no per-read table; filtered reads are rejected before they are located. npy and PS4G byte-identical |

Without `--no-tsv`, add `> raw.tsv` to keep the per-read table (needed for `--filter-stats` / `--err-stats`
columns or per-read status). For simulated reads with known founders add `--label-bed=labels.bed`.

**What the options are worth (measured).** Simulated grape rhAmpSeq amplicon samples, 61-haplotype Vitis index,
GRITS grape model, medians over 10 samples of one family; refmap before the hit-order change (`develop` at the
time), whose GRITS accuracy the change leaves within noise:

| refmap options | haplotype called correctly by name | true crossovers found within 1 Mb |
|---|---|---|
| the GRITS set above (without `--no-tsv`) | 97.0% | 79% |
| program defaults only (`--ref-prefix`, `--lift`, `--npy`, `--ps4g`, `--anchor-dist-npy`) | 46.5% | 41% |
| defaults + `--max-occ=-1` | 47.0% | 41% |

On 3 of those samples, leaving out only the three projection options gave 48.8% (standard set 96.2%); leaving
out only the read and edit filters gave 96.6%. `-l 19` against the default 31 gave byte-identical matrices on
these data. With the maize model the same ladder was 95.4% -> 45.1% (best 25 founders) and 96.8% -> 47.1%
(parents only). **Never run GRITS with refmap defaults.**

On simulated maize lines outside the reference panel, these options were reported to cut the GRITS model's SNP
error at 1x coverage by about 20-30% (held-out hybrids 11.2% -> 7.9%; [grits-overview.md](grits-overview.md), not
re-checked for this page).

Design notes: [err-profile/PLAN.md](err-profile/PLAN.md) (error-profile and span filters),
[edit-match-frac/PLAN.md](edit-match-frac/PLAN.md) (edit mode), [ed-stats/PLAN.md](ed-stats/PLAN.md)
(per-assembly edit distance), [paired-end/PLAN.md](paired-end/PLAN.md).

## Speed and memory

Standard GRITS option set, measured on a shared 64-core server (2 x 32-core AMD EPYC 9355; load 22-55 from other
jobs, so wall times ±10%), index in page cache, plain FASTQ/FASTA input. From [refmap-speed.md](refmap-speed.md):

| Input (reads) | Index | CPU-s per million reads, default | with `--no-tsv` | wall at 8 / 16 / 32 threads, default | peak memory |
|---|---|---|---|---|---|
| grape amplicon, simulated (252k, 44.7k distinct) | Vitis, 61 haplotypes | 83 | 64 | 3.3 / 2.3 / 1.7 s | 8.8 GB |
| grape skim, real (1 M) | Vitis, 61 haplotypes | 301 | 251 | 38.6 / 20.4 / 11.7 s | 10-11 GB |
| Tripsacum, real (500k) | 18 assemblies | 189 | 135 | 12.6 / 7.3 / 4.6 s | 13 GB |
| maize, simulated hybrid (1 M) | 25 NAM founders | 251 | 223 | 32.7 / 17.4 / 10.2 s | 10-12 GB |
| maize, same reads (1 M) | 88 assemblies | 436 | 407 | 55.9 / 31.0 / 18.1 s | 29 GB |

- Locating copies is 55-70% of the work; lift projection 7-17%; the whole-read search 9-21%. `--timing` prints the
  time per stage on stderr.
- Scaling is close to linear to 16 threads; for many samples run several processes at `-t 16` rather than one at
  `-t 64`. `-M` memory-maps the BWT so processes on one machine share it (the `.ssa` is still loaded per process).
- **Denser suffix array** (`ropebwt3 ssa -s 6` instead of `-s 8`): on the grape index with 1 M skim reads, memory
  10.8 -> 16.4 GB and CPU time 312 -> 144 s; output byte-identical. Building the `-s 6`
  file took 62 min at 8 threads. For the 88-assembly maize index this would mean about 49 GB more file (inferred).
- Identical reads are placed once per batch (amplicon panels: most reads are copies).
- gzip input is decompressed on one thread (about 1.5 s per million reads); for big files pass
  `<(pigz -dc reads.fq.gz)`.
- `--ed-stats` is slow: 5.3x the refmap wall time on all reads of a maize sample, 1.33x with `--ed-frac=0.1`
  ([ed-stats/PLAN.md](ed-stats/PLAN.md); measured before the speed-up).

## Accuracy

| Measurement | Data | Result | Source |
|---|---|---|---|
| Placement precision / recall, `--lift` vs the old walk | 4 maize NAM founders (B73 + B97, Ki3, CML247), 100k simulated 150 bp reads | precision 95.5%, recall 77.9% (walk 57% / 55%), ~15x faster | [results-maize.md](results-maize.md) |
| GRITS accuracy with and without the option groups | simulated grape amplicon, 61 haplotypes | 97.0% vs 46.5% (above) | [GRITS](#grits) |
| Paired-end recall | 500k simulated 150 bp pairs, in-panel maize line, 25 assemblies | refmap `--paired` loses ~1.5 pp of true-founder recall vs single-end | [paired-end/PLAN.md](paired-end/PLAN.md) |
| `--ed-stats` vs minimap2 | 1.52 M reads of a maize line outside the panel, 25 assemblies | best edit distance over the panel identical for 97.4% of reads; per read and assembly 79.4% | [ed-stats/PLAN.md](ed-stats/PLAN.md) |
| Hit order: default vs `--original-hit-order` | 5 inputs above | 0.02-0.24% of reads change status; GRITS SNP+RefCall error within ±0.023 pp on 18 simulated maize samples | [refmap-speed.md](refmap-speed.md) |

Not yet measured: `refmap` accuracy on real (not simulated) reads against an independent truth.

## All options

From `ropebwt3 refmap` with no arguments. `Usage: ropebwt3 refmap [options] <idx.fmd> <seq.fa> [...]`.

### Required and basic

| Option | Meaning [default] |
|---|---|
| `--ref-prefix=STR` | reference = sequences whose name starts with STR [required] |
| `--lift=FILE` | project assembly hits via a `ropebwt3 lift` map [required unless `--walk`] |
| `--max-occ=INT` | drop reads/anchors occurring more than INT times; <0 = auto (number of assemblies); 0 = off [0] |
| `--max-locate=INT` | locate at most INT copies of each read (refmap's analogue of `mem -p`) [256] |
| `-l INT` | minimum exact-match length: a read with no whole-read match is placed by its longest exact match of at least INT bp [31] |
| `-t INT` | threads [4] |
| `-L` | one sequence per line in the input |
| `-K NUM` | query batch size [100m] |
| `-M` | memory-map the FMD |
| `-p INT` | (shared search option; has no effect on refmap, use `--max-locate`) [0] |

### Projection through the lift

| Option | Meaning [default] |
|---|---|
| `--lift-win=NUM` | projection window [500000] |
| `--lift-mad=NUM` | maximum residual MAD [200000] |
| `--lift-local-win=NUM` | project via the nearest collinear flanking anchors within NUM bp first, falling back to the `--lift-win` median (0 = off) [0] |
| `--lift-local-tol=NUM` | collinearity tolerance for `--lift-local-win` [1000] |
| `--lift-chain-nb=INT` | with `--lift-local-win`: drop anchors not collinear with one of their next INT anchors (0 = off) [0] |
| `--lift-chain-interp` | with `--lift-chain-nb`: interpolate across indels between the kept anchors |

### Output files

| Option | Meaning [default] |
|---|---|
| `--ps4g=FILE` | PS4G v2.0 gamete-support counts (EXACT + PLACED reads) |
| `--ps4g-per-read=FILE` | per-read PS4G file (exact gameteSet per read) |
| `--npy=FILE` | dense (bin x gamete+2) numpy array |
| `--label-bed=FILE` | diploid training labels: `chrom start end sampleA [sampleB]` |
| `--bin-size=NUM` | PS4G/npy reference bin size in bp [256] |
| `--npy-binary` | npy: presence (1) instead of read counts |
| `--anchor-dist-npy` | with `--npy` and `--lift`: add the ternary read-sharing and anchor-distance blocks |
| `--anchor-dist-thresh=NUM` | bp at or under which a non-matching founder is diverged rather than deleted [2000] |
| `--target-hits=NUM` | stop once NUM PLACED/EXACT records are written (0 = off) [0] |
| `--report-occ` | append the pangenome-wide FM-index occurrence count as a trailing column |
| `--no-tsv` | no per-read table on stdout (only the files); implies `--filter-early` |
| `--timing` | time per stage on stderr (no output change) |
| `--original-hit-order` | hits in the suffix-array sampling order of refmap before Dec 2026 (reproduces earlier outputs); `--sorted-hits` = the default |

### Paired-end

| Option | Meaning [default] |
|---|---|
| `--paired` | reads are mate pairs: `R1 R2`, or one interleaved file |
| `--pe-isize=MEAN,SD` | fixed insert size [estimated per batch] |
| `--pe-slack=NUM` | bp added to the maximum insert before mates are discordant [2000] |
| `--pe-near-win=NUM` | a MOVED mate keeps the founders whose projection lies within NUM bp of its mate (0 = the mate gap) [100000] |
| `--pe-trust-exact` | a discordant EXACT + PLACED pair with no rescue moves the PLACED mate onto the EXACT one |
| `--pe-drop-disc` | FILTER discordant pairs instead of two single-end events |

### Error-profile, span and edit filters

A rejected read (or both mates of a rejected pair) is FILTERED and adds nothing to `--ps4g`/`--npy`/`--ps4g-per-read`.

| Option | Meaning [default] |
|---|---|
| `--err-max-events=INT\|auto` | maximum mismatch events (edits explaining the read against one carrier of its exact core) per read, or per pair with `--paired`; `auto` = calibrate on the first `--err-calib` reads [off] |
| `--err-calib=NUM` | reads (pairs) in the calibration pre-pass [1000000] |
| `--err-alpha=FLOAT` | auto: smallest K with P(Poisson(mu_err) > K) <= FLOAT [0.001] |
| `--err-hist=FILE` | write the calibration histogram and error-model fit (TSV) |
| `--err-stats` | append events, reference span and filter reason columns |
| `--max-ref-span=NUM` | maximum reference span in bp (EXACT: first to last reference copy; PLACED: spread of all projections; another sequence = infinite; `--paired`: both mates) (0 = off) |
| `--err-noclip` | edit mode: count edits per base, read ends never free (a contig-end overhang costs its length, a k-bp indel costs k) |
| `--err-clip-reject` | edit mode: FILTER a read whose carrier ends inside it (reason C) |
| `--err-cigar` | edit mode: append the extended CIGAR (`=XIDS`) against that carrier |
| `--min-match-frac=FLOAT` | edit mode: FILTER reads whose fraction of matching bases is below FLOAT (reason m) [0 = off] |

### Read filters

| Option | Meaning [default] |
|---|---|
| `--placed-min-chr-agree=FRAC` | PLACED: minimum fraction of projecting assemblies on the majority reference sequence (0 = off) |
| `--placed-min-proj=INT` | PLACED: minimum number of assemblies projecting through the lift (0 = off) |
| `--placed-max-spread=NUM` | PLACED: maximum spread (bp) of projections on the majority sequence (0 = off) |
| `--exact-max-ref-hits=INT` | EXACT: maximum number of reference copies (0 = off) |
| `--exact-min-asm-agree=FRAC` | EXACT: minimum fraction of projected assembly hits within `--exact-agree-dist` of the reference hit (0 = off) |
| `--exact-min-asm-proj=INT` | apply `--exact-min-asm-agree` only with at least INT projections [1] |
| `--exact-agree-dist=NUM` | distance for `--exact-min-asm-agree` [100000] |
| `--min-core-len=INT` | EXACT/PLACED: minimum exact-match length (0 = off) |
| `--filter-early` | single-end: reject reads failing `--min-core-len` or `--err-max-events` before locating them (faster); npy/PS4G unchanged, their table rows are FILTERED with no hit list |
| `--filter-stats` | append the filter features and reason as columns |

### Edit-distance statistics (placement output unchanged)

| Option | Meaning [default] |
|---|---|
| `--ed-stats=FILE` | per read (per pair with `--paired`): best edit distance to each assembly; TSV, or a uint8 matrix if FILE ends in `.npy` (255 = NA, last column = flags) |
| `--ed-hist=FILE` | histograms: best over the panel, per assembly, closest distinct wrong copy, assemblies at the best value, sequencing-error fit |
| `--ed-max=INT` | edit cap [8] |
| `--ed-tiles=INT` | disjoint exact seeds per read; exact up to INT-1 edits [4] |
| `--ed-max-occ=NUM` | skip a tile occurring more than NUM times [1000] |
| `--ed-budget=NUM` | expanded search states per tile [2000] |
| `--ed-max-loc=INT` | copies located per aligned interval [64] |
| `--ed-frac=FLOAT` | compute for a fixed hash subsample of this fraction of reads [1] |

## Deprecated

Superseded and to be removed; listed only so old scripts can be migrated. **Do not use them for new work.**

| Options | What it was | Use instead |
|---|---|---|
| `--walk`, `--max-walk=NUM` [5000], `--walk-mode=consensus\|strict\|per-assembly`, `--two-flank`, `--max-bracket=NUM` [0] | flank walking: walk outward through the assemblies until each flank reaches shared sequence; slow (~15x slower than `--lift`) and less precise. `refmap` requires an explicit `--lift` or `--walk` | `--lift` |
| `--kmer=INT`, `--kmer-step=INT` [15], `--min-agree=INT` [2], `--kmer-cluster=NUM` [2000] | place a read by agreement of its k-mers; no PS4G/npy output | `chain` ([chain.md](chain.md)) |

**`--walk` details.** `--walk-mode` decides what happens when carriers disagree inside a flank: `consensus`
(default) follows the base most carriers have, so one divergent carrier does not derail the walk; `strict` stops at
the first disagreement (in the toy example the Ki3 SNP makes `ins_query` `ONE_SIDE`, only `cR` reported);
`per-assembly` walks each carrier separately and prints one line per carrier. `--max-walk` caps how far each flank
walks: a read inside an insertion longer than the cap stays `UNPLACED`. `ONE_SIDE` (only one flank anchored) has low
precision; `--two-flank` drops it. Examples of each mode are in [examples/refmap.out](examples/refmap.out).

**`--kmer` details.** The read is tiled into k-mers (for example `--kmer 75`, with `--lift`), each is projected,
and the read is placed only where `--min-agree` k-mers agree within `--kmer-cluster` bp. A k-mer containing a
sequencing error has no exact match and does not vote. It adds four columns: `nVote`, `agree`, `second` (k-mers at
the runner-up locus) and a calibrated `MAPQ`.
