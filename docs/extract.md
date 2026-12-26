# Reading sequence out of an index: `isa` and `extract`

`ropebwt3 extract` returns the sequence of any stretch of any (or all) genomes in the index, read straight from
the index, so the FASTA files are not needed. You can ask in two ways:

1. **In the genome's own coordinates**: "give me `Oh43_chr1` from 1,000,000 to 1,008,000".
2. **In reference coordinates, from another genome or all founders** (`--lift`): "give me the part of `Oh43` (or
   `--to=ALL --include-ref`) that corresponds to B73 `chr1:1,000,000-1,008,000`". `extract` translates the reference
   interval with the same lift file that `refmap` uses, snaps the boundaries, and returns the sequence (or a
   6-column BED with `--project-only --bed`).

![How lift + isa + boundary snapping extracts any founder](diagrams/lift-and-extract.svg)

> **New in `LIFT\2` & `extract`:**
> - `--to=ALL` or comma-separated `--to=Oh43,Mo17,Ki3` extracts multiple founders in one command (headers `><qid>|<assembly>`).
> - `--include-ref` prepends the reference sequence when using `--to=ALL` or a list.
> - `--bed` (with `--project-only`) outputs standard 6-column BED for direct `bedtools` piping.
> - `LIFT\2` stores `k` automatically (so `--lift-k` is optional for `LIFT\2` files), and `-M` mmaps both `.fmd` and `.lift`.
> - `-f -` streams stdin queries in 4,096-row batches without buffering all of stdin in memory.
> - Reference-position indexing uses all `-t` threads (`rb3_lift_ridx_build_mt`).

The exact coordinate rules, how entry points are chosen, how ends are snapped, every `--project-only` code and the
full measurements are in [extract/DETAILS.md](extract/DETAILS.md).

## Examples

```sh
# once per index: needs pan.fmd.ssa and pan.fmd.len.gz; writes pan.fmd.isa
ropebwt3 isa pan.fmd

# 1. by the genome's own coordinates (':-' = reverse complement)
ropebwt3 extract pan.fmd Oh43_chr1:1000000-1008000 Mo17_chr3:5000-5100:-
ropebwt3 extract -t 4 -f queries.tsv pan.fmd > out.fa      # TSV: qid contig start end [strand]

# 2. a reference interval, taken from founder Oh43 (pass the -k the lift was built with)
ropebwt3 extract --lift=pan.k50_s200.lift --lift-k=50 --ref-prefix=B73 --to=Oh43 pan.fmd B73_chr1:1000000-1008000
# only report where the reference intervals land in each founder, without the sequence
ropebwt3 extract --lift=pan.k50_s200.lift --lift-k=50 --ref-prefix=B73 --project-only -f ref.tsv pan.fmd > proj.tsv
```

## Why `isa`

The index can only be read backwards from fixed starting points. Without them, getting a piece from the middle of
a chromosome means walking from the chromosome's end (about a minute for maize). `ropebwt3 isa` records a starting
point about every 4 kb, so `extract` only walks a few kb. Without the `.isa` file, `extract` (and `asmqc-idx`)
rebuild the same table in memory each run, from the `.ssa`.

## Inputs and outputs

**Coordinates.** Positions start at 0 and the end is not included: `CONTIG:START-END` is the same as
`samtools faidx CONTIG:START+1-END`. Contig names are the full names in the index (as in `.len.gz`, e.g.
`Oh43_chr1`). `:-` returns the reverse complement. Bases come back as upper-case `A`, `C`, `G`, `T` or `N`.

**Queries from a file (`-f`, `-` = stdin).** One query per line, tab-separated: `qid contig start end [strand]`.
With `--lift`: `qid ref_contig ref_start ref_end [assembly]`, where `assembly` can replace `--to` per line. Extra
columns are ignored, one header line is allowed and `#` lines are skipped.

**Output.** FASTA, named by `qid` (or by the region as typed). With `--lift` the header also gives where the piece
came from: `>qid Oh43_chr1:START-END:STRAND ref=B73_chr1:START-END`.

**Bad queries.** An unknown contig, a malformed region or an interval past the contig end is reported on stderr
and skipped; the other queries still run, and the exit status is 1. `--clamp` trims an interval that runs past the
contig end instead of rejecting it. Failed translations (below) are reported but do not change the exit status.

**`--project-only` output** is a table, one row per query:

| Columns | Meaning |
|---|---|
| `qid ref_contig ref_start ref_end assembly` | the query |
| `contig start end strand` | where it lands in the founder |
| `status` | `ok` (`ok_clamped` with `--clamp`), or why it failed |
| `method` | how each end was translated |
| `snap`, `snap_shift` | whether each end was snapped, and by how many bp it moved |
| `raw_start`, `raw_end` | the translation before snapping, given even when the row failed |

## How a reference interval is translated into a founder (`--lift`)

- Each end is translated using the nearest lift anchors on both sides (anchors are short sequences found in both
  the reference and the founder, at known positions).
- Anchors are a few hundred bp apart, so an insertion or deletion between an anchor and the end would shift the
  translated end. `extract` therefore **snaps** each end: it aligns 64 bp of reference on each side of the end to
  the founder near the predicted spot, and moves the end to the exact matching base. `--no-snap` turns this off.
- Neighbouring intervals translated separately meet exactly, with no gap or overlap, even when the boundary falls
  inside a deletion.
- Where the founder's copy is inverted relative to the reference, the sequence is reverse-complemented, so it
  always reads in reference orientation.
- `extract` never guesses. A query **fails**, with the reason on stderr and in the `status` column of
  `--project-only`, if an end has no confident translation; the two ends land on different contigs or strands;
  the translated piece is implausibly long (more than `--max-span-excess` bp longer **and** more than
  `--max-span-ratio` times as long as the reference interval); or the whole interval is deleted in the founder.
- **Pass `--lift-k` when the lift was not built with the default `-k 100`** (for example the `-k 50` lift used for
  GRITS). The lift file does not record it, and it shifts results in inverted regions by k-1 bp.

## Options

From `ropebwt3 isa` and `ropebwt3 extract` with no arguments.

### `isa`

| Option | Meaning [default] |
|---|---|
| `-b INT` | keep at most one entry per 2^INT bases of each sequence [12] |
| `-2` | also sample reverse-complement strings (`extract` never needs them) [forward only] |
| `-o FILE` | output file [`<idx.fmd>.isa`] |

### `extract`

| Option | Meaning [default] |
|---|---|
| `-f FILE` | queries from a TSV (`-` = stdin), see above |
| `--clamp` | clip intervals to the contig instead of rejecting them |
| `-I FILE` | entry points from `ropebwt3 isa` [`<idx.fmd>.isa`; if absent, derived in memory from `<idx.fmd>.ssa`] |
| `-M` | load the FMD via mmap |
| `-t INT` | threads [1] |
| `--lift=FILE` | `ropebwt3 lift` map; queries are then reference intervals |
| `--ref-prefix=STR` | reference contig name prefix, e.g. B73 (validates reference contigs) |
| `--to=ASM` | target assembly (name prefix before `_`) for region queries and TSV rows without an assembly column |
| `--project-only` | print the projected interval as TSV, do not extract |
| `--lift-win=NUM`, `--lift-mad=NUM` | projection window / maximum residual MAD [500000, 200000] |
| `--lift-local-win=NUM` | nearest collinear flanking anchors within NUM bp first; 0 = off, the wide median only (refmap's built-in default) [20000] |
| `--lift-local-tol=NUM` | collinearity tolerance for `--lift-local-win` [1000] |
| `--lift-min-support=INT` | minimum anchors for the median fit (refmap uses 4) [4] |
| `--lift-k=INT` | the `-k` the lift was built with; only shifts projections onto inverted loci by k-1 [100] |
| `--max-span-excess=NUM`, `--max-span-ratio=FLOAT` | fail a projection whose span exceeds the reference interval by more than NUM bp and is more than FLOAT times as long; 0 for either turns the check off [50000, 3.0] |
| `--no-snap` | keep the lift projection as is [snap on] |
| `--snap-flank=INT` | reference flank aligned at each end [64] |
| `--snap-radius=NUM`, `--snap-radius2=NUM` | founder window around the projection; the second (0 = off) is tried when the first gives low identity [200, 6000] |
| `--snap-min-id=FLOAT` | minimum gap-compressed identity of the flank alignment [0.85] |
| `--snap-margin=INT` | ambiguous if another placement scores within INT of the best [5] |
| `-w INT` | FASTA line width, 0 = one line [0] |

## Accuracy and speed

From [extract/DETAILS.md](extract/DETAILS.md):

- **Accuracy.** On a simulated pangenome (3 chromosomes of 150-300 kb, 5 founders with 1% SNPs, small and 0.5-5 kb
  indels; 500 random 8 kb reference windows, `s200` lift), 98.8% of translated intervals were exactly right with
  snapping (99.4% of ends), against 44.6% with `--no-snap` and 0.2% with refmap's wide median projection
  (`--lift-local-win=0`, no snap).
- **Speed.** 1,000 random 8 kb pieces across all 25 assemblies of a maize index: 6.5 s on one thread, 1.5 s with
  `-t 4`, plus 1.6 s to load the FMD (5.0 GB memory; `-M` memory-maps it). Translated from the reference with
  snapping: 47.0 s on one thread, 12.5 s with `-t 4`.
- **`isa` run time.** 7 s for a 112-assembly cassava index (0.24 GB file), 18 s for an 88-assembly maize index
  (0.58 GB), one thread, from the build logs ([build.md](build.md#measured-run-times-memory-and-disk)).

## Upstream `get`

`ropebwt3 get pan.fmd N` prints the N-th sequence of the BWT, counting both strands (contig *i* in `.len.gz` order
is sequence 2*i*). `extract` by name is usually easier.
