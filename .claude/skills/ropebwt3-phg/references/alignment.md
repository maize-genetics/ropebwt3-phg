# Aligning reads and reading sequence out of an index

Full documentation in the repository: `docs/refmap.md` (refmap: statuses, PS4G/npy, paired-end, the GRITS option
set, speed, every option), `docs/chain.md`, `docs/extract.md`, `docs/original-commands.md` (mem, sw and the other
upstream commands); the toy walk-through and `--target-hits` are in `docs/refmap.md` too.
`ropebwt3 <command>` with no arguments prints every option.

## `refmap`: place reads on the reference through the pangenome

`refmap` finds each read in the index and reports where it sits on the **reference** assembly. A read that
occurs in the reference is reported at its own position; a read found only in other assemblies is translated
to the reference through the lift. This is what lets reads from sequence absent from the reference (e.g. an
insertion in another line) still get a reference position.

```sh
ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 --lift=pan.k50_s200.lift -t 8 \
    --ps4g=sample.ps4g --npy=sample.npy pan.fmd reads.fq.gz > sample.tsv 2> sample.log
```

- Needs `pan.fmd` with `pan.fmd.ssa` and `pan.fmd.len.gz` beside it, and a lift. `--lift` is required
  (the old `--walk` mode is deprecated).
- Reads: FASTA or FASTQ, gzipped or not; several files are read one after another. For pairs, `--paired`
  with `R1 R2` (or one interleaved file): each pair then counts once in the PS4G/npy (`docs/refmap.md`, "Paired-end reads").
- `--max-occ=-1` drops reads that occur more times than there are assemblies (repeats); it is the main
  precision setting. The log says `auto --max-occ = N (distinct taxa)`.
- The log also says `X of Y sequences marked as reference`: X should be the reference's contig count. More
  means another assembly's name starts with the reference name (see troubleshooting).
- Only need the matrix (GRITS)? Add `--no-tsv` and drop the `> sample.tsv`: no per-read table, filtered reads
  are rejected before they are located (6-27% less CPU), `--npy`/`--ps4g` byte-identical. Keep the table when
  something reads it (per-read status, `--filter-stats`/`--err-stats` columns, read names). Status counts
  only: the log line `rows by status` has them.
- Hit order: since Dec 2026 hits are ordered by (sequence, position); `--original-hit-order` reproduces
  earlier outputs byte for byte (`docs/refmap-speed.md`).
- Memory and time: see the measured numbers in `building.md` (about 14-17 GB and ~20 min for a 1x maize
  sample on a 25-35 genome index with 8 threads).

### The per-read table (stdout)

One tab-separated line per read, no header:

| # | Column | Meaning |
|---|---|---|
| 1 | name | read name |
| 2 | qlen | read length |
| 3 | status | see below |
| 4 | nCarrier | number of assemblies the read was found in (PLACED); 0 for EXACT |
| 5 | carriers | those assemblies with strand, or `.` |
| 6 | refName | reference contig, full name (e.g. `B73_chr1`), or `.` |
| 7 | strand | `+` / `-` on the reference |
| 8-9 | cL, cR | reference coordinates (0-based start / end for EXACT; for PLACED the projected point, often cL = cR) |
| 10 | span | cR - cL |
| 11 | insSize | implied inserted size in the carriers (approximate when only part of the read matched) |

Options such as `--report-occ`, `--paired`, `--err-stats`, `--err-cigar` and `--filter-stats` append columns;
each is described in `ropebwt3 refmap` and `docs/refmap.md`.

### Status values (as implemented in `search.c`)

| Status | Meaning |
|---|---|
| `EXACT` | the read occurs in the reference itself; cL/cR are its position. **This does not always mean the whole read matched**: when the whole read has no exact match anywhere (e.g. one sequencing error), refmap falls back to the read's longest exact piece of at least `-l` bp (default 31), and the status is EXACT if *that piece* is found in the reference. Also, only the first `--max-locate` (256) copies are looked at; a read whose reference copy is not among them is called PLACED. |
| `PLACED` | the read (or its longest exact piece) occurs only in other assemblies, or its reference copy was not sampled; its position is translated to the reference through the lift |
| `MULTI` | occurs more than `--max-occ` times (repeat); deliberately not placed |
| `FILTERED` | rejected by one of the optional read filters (off unless you pass them) |
| `UNPLACED` | nothing of at least `-l` bp is in any assembly, or the lift gave no confident position |
| `ONE_SIDE` | only with the deprecated `--walk` |

Only EXACT and PLACED reads contribute to `--ps4g`, `--npy` and `--ps4g-per-read`. A quick summary:
`cut -f3 sample.tsv | sort | uniq -c`.

### Files for GRITS and other downstream tools

| Option | File(s) | Content |
|---|---|---|
| `--ps4g=F` | `F` | PS4G v2.0: header with each assembly ("gamete"), its index and read count, then `gameteSet refContig refPosBinned count` rows (reads supporting that set of assemblies in that bin) |
| `--ps4g-per-read=F` | `F` | `readName refContig refPos gameteSet`, one row per EXACT/PLACED read |
| `--npy=F` | `F`, `F.bins.tsv`, `F.gametes.tsv` | dense int32 array, one row per (bin, set of assemblies): a read count per assembly plus two label columns; `bins.tsv` gives each row's contig and bin, `gametes.tsv` the column order |
| `--anchor-dist-npy` (with `--npy`) | adds `F.layout.tsv` | widens each row with a match / diverged / deletion state and the distance to the nearest lift anchor, per assembly; `layout.tsv` gives the column ranges |
| `--label-bed=F` | | fills the label columns from a BED of known founders (training on simulated reads) |

- `refContig` drops the assembly prefix (`B73_chr1` -> `chr1`); `refPosBinned` = position / `--bin-size` (256).
- Assemblies are numbered in **sorted name order**, not index order; always map columns through
  `gametes.tsv` or the PS4G header.

### Running refmap for GRITS

The GRITS founder-imputation model expects one specific refmap flag set, a lift built with `-k 50 -s 200`, and
an index of exactly the founder panel it was trained on (same assemblies; for the published maize model,
B73 plus the NAM founders). The flag set is documented in this repository's `docs/refmap.md`, section "GRITS" (also
in the README, section 3). To run GRITS itself, use the GRITS repository (https://github.com/maize-genetics/grits):
its run guide `docs/run-sample.md` and its `grits-run-sample` skill (`scripts/align_sample.sh`) run this
alignment with the flags the model was evaluated with, then the windowing and decoding. Prefer that script to
typing the flags; if the two ever differ, the GRITS repository is the one that matches the model.

What those flags do, in plain language: `docs/grits-overview.md`. When only the npy is used, `--no-tsv` is safe to add
(identical npy/PS4G, faster).

## `chain`: RNA-seq reads

`chain` joins a read's exact matches across splice junctions and writes per-read PS4G rows anchored on the
reference (`--ref-prefix` required; `--lift` adds breakpoint placement for sequence absent from the
reference). Same `--ps4g` / `--npy` / `--anchor-dist-npy` outputs as refmap. See `docs/chain.md` and `ropebwt3 chain` for its options.

## Upstream search commands

From the original ropebwt3 and unchanged in purpose: `mem` (maximal exact matches; `-p INT` reports up to INT
positions and then needs `.ssa` / `.len.gz`), `sw` (local alignment, PAF output), `hapdiv`, `suffix`,
`kount`. `mem` and `sw` also take `--paired` here. These report matches against every assembly; they do not
translate to the reference (that is what refmap is for).

## Reading sequence out of an index

The index holds every assembly, so the FASTA files are not needed to get sequence back.

```sh
ropebwt3 isa pan.fmd          # once: writes pan.fmd.isa (needs .ssa and .len.gz); seconds
# by an assembly's own coordinates: 0-based, end not included; ":-" = reverse complement
ropebwt3 extract pan.fmd Oh43_chr1:1000000-1008000 Mo17_chr3:5000-5100:-
ropebwt3 extract -t 4 -f queries.tsv pan.fmd > out.fa     # TSV: qid contig start end [strand]
# a reference interval, taken from another assembly through the lift (pass the lift's -k)
ropebwt3 extract --lift=pan.k50_s200.lift --lift-k=50 --ref-prefix=B73 --to=Oh43 pan.fmd B73_chr1:1000000-1008000
# only where reference intervals land in each assembly, no sequence
ropebwt3 extract --lift=pan.k50_s200.lift --lift-k=50 --ref-prefix=B73 --project-only -f ref.tsv pan.fmd > proj.tsv
```

- `CONTIG:START-END` here equals `samtools faidx CONTIG:START+1-END`. Contig names are the full index names
  (as in `.len.gz`). Output is FASTA in upper case ACGTN.
- Without `.isa`, `extract` rebuilds the entry points in memory each run (slower start).
- Bad queries are reported on stderr and skipped, with exit status 1; failed lift translations are reported but
  do not change the exit status. With `--lift` the header says where the piece came from.
- `--lift-k` must be the `-k` the lift was built with (default 100); it only matters for inverted regions.
- `docs/extract.md` and `docs/extract/DETAILS.md` explain the translation and its
  failure codes.

`ropebwt3 get IDX N` (upstream) prints the N-th sequence of the BWT, counting both strands: contig i (0-based,
in `.len.gz` order) is sequence 2i, its reverse complement 2i+1. `extract` by name is usually easier.
