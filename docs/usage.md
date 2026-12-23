# `ropebwt3 refmap` — usage guide

Place a query sequence on a designated **reference genome** inside a multi-genome
(pangenome) index — including when the query is **absent from the reference**
because it falls inside an insertion (a deletion on the reference side) and so
has no exact match there.

A complete, runnable example lives in [`docs/examples/`](examples/); this guide
walks through it.

---

## 1. When to use it

You have one BWT index built from many genomes of a species (e.g. the 26 maize
NAM founders), and one of them is the reference (e.g. B73). You have a short
query (say 150 bp) that hits several genomes but **not** the reference, because
the region is part of an insertion relative to the reference. `mem` and `sw`
cannot give you a reference coordinate for it; `refmap` can.

`refmap` places such a query by **`--lift`**, which is required. It projects the carrier
hit to a reference coordinate through a precomputed carrier→reference map (the "second
SSA", built once by `ropebwt3 lift`). It is fast and accurate for bulk read placement
(95.5% precision, 77.9% recall, ~15× faster than the old walk on a 4-genome maize
benchmark). See [lift-second-ssa.md](lift-second-ssa.md).

The older **walk** (`--walk`, **deprecated**) instead walks outward through the carriers
to the insertion breakpoints. It brackets the breakpoint and reports the inserted size,
but it is slow, no longer the default, and will be removed. It is described below only
so existing scripts can be migrated.

For reads that should be filtered or paired (the GRITS pipeline), and for every option, see
[refmap.md](refmap.md); this guide covers the basics.

If the query *is* present in the reference, `refmap` reports its exact
coordinates (`status = EXACT`) instead. A query occurring more than `--max-occ`
times (a repeat/retro) is reported as `MULTI` and not placed.

---

## 2. Requirements

`refmap` needs the full index triad next to `<base>`:

| File | Built by | Purpose |
|---|---|---|
| `<base>.fmd` | `ropebwt3 build -d` | the BWT itself |
| `<base>.fmd.ssa` | `ropebwt3 ssa` | sampled suffix array → coordinates |
| `<base>.fmd.len.gz` | `seqtk comp` / awk | sequence names and lengths |
| `<base>.lift` | `ropebwt3 lift` | carrier→reference map, for `--lift` (required) |

The reference is selected by **sequence-name prefix**, so name the reference
sequences with a common prefix (e.g. `B73_chr1`, `B73_chr2`, …) distinct from
the other genomes.

On macOS build the tool with `make omp=0` (Apple clang lacks `-fopenmp`), or `sh build-omp.sh`
for an OpenMP build. Intel and Apple-silicon Macs both build: on ARM the Makefile compiles ksw2
through the bundled `sse2neon` header instead of `-msse4.1`.

---

## 3. Input files

### Pangenome FASTA — [`docs/examples/pangenome.fa`](examples/pangenome.fa)

Seven sequences: the reference `B73_chr1` (= flank `A` + flank `B`) and six
carriers (= `A` + a 500 bp insertion + `B`). One carrier (`Ki3_chr1`) has a SNP
inside the insertion.

```
>B73_chr1
GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG...
>Mo17_chr1
...
>Ki3_chr1
...
>B97_chr1
...
```

### Query FASTA — [`docs/examples/queries.fa`](examples/queries.fa)

```
>ins_query 150 bp from the middle of the insertion; absent from the reference
GTATCTATATAAGCAGGGGAGGGGAAACATTTGTTCTCAGCCGGTGACTCCTAATGCTAA...
>ins_query_rc reverse complement of ins_query
...
>ref_query spans the A|B junction; present in the reference
...
>ins_query_1snp ins_query with one mismatch (no end-to-end carrier match)
...
>unrelated random sequence, in no genome
...
```

---

## 4. Building the index and running

The script [`docs/examples/run.sh`](examples/run.sh) does all of it. From the
repository root, after `make omp=0`:

```sh
sh docs/examples/run.sh
```

which runs:

```sh
# 1. BWT (static FMD format)
ropebwt3 build -d -o docs/examples/pangenome.fmd docs/examples/pangenome.fa

# 2. sampled suffix array
ropebwt3 ssa -s8 -o docs/examples/pangenome.fmd.ssa docs/examples/pangenome.fmd

# 3. names + lengths (seqtk alternative shown; the script uses awk)
seqtk comp docs/examples/pangenome.fa | cut -f1,2 | gzip > docs/examples/pangenome.fmd.len.gz

# 4. build the lift map once, then place by projection.
#    (tiny example uses -k 31 -s 10; real genomes: defaults -k 100 -s 2000, ref FASTA)
ropebwt3 lift --ref-prefix=B73 -k 31 -s 10 -o docs/examples/pangenome.lift \
  docs/examples/pangenome.fmd docs/examples/pangenome.fa
ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 --lift docs/examples/pangenome.lift \
  docs/examples/pangenome.fmd docs/examples/queries.fa

# 5. DEPRECATED: the old flank walk (needs no lift; must be requested with --walk)
ropebwt3 refmap --ref-prefix=B73 --walk docs/examples/pangenome.fmd docs/examples/queries.fa
```

---

## 5. Output

One tab-separated line per query. Full captured output (with a column legend and
the strict / per-assembly variants) is in
[`docs/examples/refmap.out`](examples/refmap.out).

The output below is from the walk (step 5), because on this 1,100 bp toy it shows the
breakpoint exactly. The `--lift` run (step 4) gives the same statuses, but places the
insertion queries at an approximate single coordinate (`cL = cR = 500`, `insSize` 0): the
projection is built for whole genomes, and on a toy this small it can only be approximate.

```
qname          qlen status   nCar carriers                       refName  strand cL  cR  span ins
ins_query       150 PLACED      6 Oh43,B97,CML247,Mo17,Ki3,Tx303 B73_chr1 +      300 300 0    500
ins_query_rc    150 PLACED      6 Oh43,B97,CML247,Mo17,Ki3,Tx303 B73_chr1 -      300 300 0    500
ref_query       150 EXACT       0 .                              B73_chr1 +      250 400 150  0
ins_query_1snp  150 PLACED      6 Oh43,B97,CML247,Mo17,Ki3,Tx303 B73_chr1 +      300 300 0    575
unrelated       120 UNPLACED    0 .                              .        .      .   .   .    .
```

### Columns

| # | Field | Meaning |
|---|---|---|
| 1 | qname | query name |
| 2 | qlen | query length |
| 3 | status | `EXACT`, `PLACED`, `MULTI`, `FILTERED`, `UNPLACED` (or `ONE_SIDE`, walk only) |
| 4 | nCarrier | number of carrier genomes the query was found in |
| 5 | carriers | carrier names with strand (`name:+`/`name:-`), or `.` |
| 6 | refName | reference sequence placed on, or `.` |
| 7 | strand | reference strand (`+`/`-`) |
| 8 | cL | reference coordinate of the **left** breakpoint, or `.` |
| 9 | cR | reference coordinate of the **right** breakpoint, or `.` |
| 10 | refSpan | `cR - cL`; reference bases spanned (0 = clean insertion point) |
| 11 | insSize | implied inserted size in the carriers (bp) |
| 12 | occ | *(only with `--report-occ`)* raw FM-index occurrence count, i.e. a "copy number" |

Other options (`--paired`, `--err-stats`, `--err-cigar`, `--filter-stats`) append further
columns; each is described with its option in [refmap.md](refmap.md#the-per-read-table-standard-output).

#### `--report-occ`: copy number, off by default

`--report-occ` appends one more trailing column: the exact number of places the
query's sequence occurs across the whole pangenome (reference + every founder),
before any `--max-occ`/carrier-cap truncation touches it. It is off by default —
passing no flag reproduces today's output byte-for-byte; existing consumers of
this TSV are unaffected until they opt in.

This is a genuine, uncapped occurrence count, not an approximation: it is the
same FM-index interval size that already drives the `MULTI` cutoff internally
(`--max-occ`), just exposed per row instead of being discarded. It is
**pangenome-wide** (a locus conserved across many founders reports a
correspondingly larger `occ`, not a per-genome copy number for one specific
assembly) and it is **not** inflated by a fixed factor for dual-strand
indexing — a truly single-copy locus present in exactly one assembly reports
`occ = 1` (verified directly against a known-unique example), and a genuine
inverted/palindromic repeat correctly reports a higher count, which is real
signal, not an artifact to divide away. For `MULTI` rows it is the count that
triggered the rejection (typically well above `--max-occ`); for `--kmer` mode
results it is always `0` (no single whole-query interval exists in that
tiled-agreement algorithm).

```
$ ropebwt3 refmap --ref-prefix=B73 --max-occ=-1 --lift lift.fmd.lift --report-occ idx.fmd reads.fq
qname   qlen status  nCar carriers                 refName  strand cL        cR        span ins occ
read_a  151  PLACED  11   Oh43,CML52,Oh7B,...       B73_chr2 +      207852601 207852601 0    0   11
read_b  151  EXACT   0    .                         B73_chr7 +      143503881 143504032 151  0   6
read_c  151  MULTI   0    .                         .        .      .         .         .    .   91
```


### How to read the example

* **`ins_query`** is absent from B73 but found in all six carriers. `refmap`
  places it at **B73_chr1:300**, exactly the `A|B` junction, with `refSpan = 0`
  (a clean insertion point) and `insSize = 500` (the true insertion length). This
  is the headline use case: a query that *cannot* be found in the reference by
  exact matching gets a correct reference coordinate.
* **`ins_query_rc`** gives the same locus on the `-` strand — coordinates are
  strand-aware.
* **`ref_query`** is in the reference, so `status = EXACT` and `cL`/`cR` are its
  direct coordinates (250–400).
* **`ins_query_1snp`** has a mismatch and matches no carrier end to end, yet is
  still placed at 300 via its longest exact core. Note `insSize = 575` is
  **approximate** in this fallback case (the exact core is shorter than the
  query); the location is correct.
* **`unrelated`** is in no genome → `UNPLACED`.

### Status values

| status | meaning |
|---|---|
| `PLACED` | placed on the reference: `--lift` projection, or (walk) both flanks re-anchored and `cL`/`cR` bracket the query |
| `ONE_SIDE` | walk only: one flank anchored (the other diverges or is too far) — low precision; `--two-flank` or `--lift` avoids it |
| `EXACT` | the query occurs in the reference itself; `cL`/`cR` are its coordinates |
| `MULTI` | the query occurs more than `--max-occ` times (repeat/retro); deliberately not placed |
| `FILTERED` | rejected by one of the optional read filters (off by default; see [refmap.md](refmap.md#grits)); adds nothing to `--ps4g`/`--npy` |
| `UNPLACED` | the query is in no genome; the walk found no anchor within `--max-walk`; or `--lift` found no confident collinear projection (the NULL slot) |

> **Microhomology.** With real sequence, the inserted bases often share a few
> bases with the flanks, so `cL` and `cR` can differ by a few bp and `refSpan`
> is small but non-zero. That is correct — it reflects genuine breakpoint
> ambiguity, not an error. (This example uses sequence with no microhomology, so
> `cL == cR == 300`.)

---

## 6. Options

```
--ref-prefix=STR   reference = sequences whose name starts with STR   [required]
--lift=FILE        project carrier hits via a `ropebwt3 lift` map     [required]
--lift-win=NUM     lift projection window                             [500000]
--lift-mad=NUM     lift max residual MAD (bp) before returning NULL   [200000]
--lift-local-win=NUM, --lift-chain-nb=INT, --lift-chain-interp
                   more precise projection (the GRITS "PLACED fix"; see refmap.md)
--max-occ=N        drop queries/anchors occurring > N times (MULTI); N<0 = auto (#taxa); 0 = off [0]
-l INT             min exact-match length: a read with no whole-read match is placed
                   by its longest exact match of at least INT bp                [31]
-t INT             number of threads                                  [4]
-L                 one sequence per line in the input
--ps4g=FILE        write PS4G v2.0 gamete-support counts (EXACT+PLACED reads)
--npy=FILE         write a dense (bin x gamete+2) numpy training/inference array
--label-bed=FILE   diploid training labels: chrom start end sampleA [sampleB]
--bin-size=NUM     PS4G/npy reference position bin size in bp        [256]
--npy-binary       npy: write presence (1) instead of read counts
--target-hits=NUM  stop once NUM PLACED/EXACT records are written (0 = off) [0]
--report-occ       append a trailing "copy number" column (0 = off, opt-in)

Speed (see [refmap-speed.md](refmap-speed.md)):
--no-tsv           no per-read table on stdout (only the --npy/--ps4g files); implies --filter-early
--filter-early     single-end: reject reads failing --min-core-len/--err-max-events before
                   locating them; npy/PS4G unchanged, table rows of those reads lose their hits
--original-hit-order  hits in the SA-sampling order of refmap before Dec 2026: reproduces earlier
                   outputs byte for byte. The default orders hits by (sequence, position), so its output
                   does not depend on `ssa -s`; ties (first reference copy, copy kept per assembly,
                   carrier order) and so 0.02-0.24% of reads differ from the old order
--sorted-hits      = the default (accepted for old command lines)
--timing           time per stage on stderr (no output change)

Deprecated (documented only for migrating old scripts):
--walk             use the old flank walk instead of --lift
--max-walk=NUM     walk: max bases to walk outward per flank          [5000]
--walk-mode=STR    walk: consensus | strict | per-assembly            [consensus]
--two-flank        walk: require both flanks to anchor (drops ONE_SIDE)
--kmer=INT         place a read from INT-bp k-mers by agreement (0 = off, whole-read)
--kmer-step=INT, --min-agree=INT, --kmer-cluster=NUM   --kmer tuning
```

Paired-end input, the read filters, the edit-distance filter and statistics, and
`--ps4g-per-read`/`--max-locate` are listed by `ropebwt3 refmap` with no arguments and
explained in [refmap.md](refmap.md).

### `--lift`

Build the map once with `ropebwt3 lift` (see
[lift-second-ssa.md](lift-second-ssa.md)), then pass `--lift FILE` to `refmap`.
Each carrier hit is projected to a reference coordinate by a windowed slope=±1
robust fit; where there is no confident collinear support the read is left
`UNPLACED` (the NULL slot) rather than placed wrong. This is faster and more
precise than the old walk. Pair it with `--max-occ=-1` so
repeat/retro reads are flagged `MULTI`.

### `--kmer` (deprecated)

> **Deprecated.** Use `chain` for multi-seed agreement instead (see [chain.md](chain.md)). Kept here
> only for migrating old scripts.

Real reads carry sequencing error, so a 150 bp read rarely matches the index
exactly. `--kmer 75` (with `--lift`) instead tiles the read into 75 bp k-mers,
projects each, and places the read only where `--min-agree` distinct k-mers concur
on a locus (within `--kmer-cluster` bp). An error-containing k-mer has no
full-length exact match and simply doesn't vote, so error is tolerated; requiring
agreement rejects lone paralogous k-mers, so precision rises — and the advantage
grows with error rate (e.g. at 2% substitution, precision 75.7%→88.1%). The cost
is recall, making this a high-precision mode suited to genotyping. Denser tiling
(`--kmer-step`) or higher `--min-agree` trade recall for still more precision.

`--kmer` also appends four **per-placement confidence** columns: `nVote`
(informative k-mers), `agree` (k-mers supporting the placement), `second` (k-mers
at the runner-up locus), and a calibrated `MAPQ`. The agreeing-k-mer count is a
well-calibrated, error-robust precision predictor (`agree≥4` ≈ 95% precision) and
`second≈agree` flags an ambiguous tie; `MAPQ = -10·log10(1-precision)` from a
maize-NAM-calibrated table lets you threshold directly (cumulative precision at
1% error: MAPQ≥9 → 92%, ≥13 → 97%). The raw counts are there for custom rules.

### `--walk-mode` (deprecated, `--walk` only)

When carriers disagree within a flank (here `Ki3_chr1` has a SNP in the
insertion):

* **`consensus`** (default) follows the base supported by the most carriers, so a
  single divergent carrier does not derail the walk.
* **`strict`** stops at the first disagreement. In the example the Ki3 SNP sits in
  the left flank, so the left anchor fails and `ins_query` becomes `ONE_SIDE`
  (only `cR` reported).
* **`per-assembly`** walks each carrier individually and prints one line per
  carrier — useful when carriers carry different insertion alleles. Ki3 still
  places correctly because its own path is followed through its SNP.

See the strict and per-assembly blocks in
[`docs/examples/refmap.out`](examples/refmap.out).

### `--max-walk` (deprecated, `--walk` only)

Caps how far each flank walks outward. A query buried inside an insertion larger
than the cap stays `UNPLACED` (no reference anchor is reached). Raise it for
large structural variants at the cost of more work per query.

## 7. PS4G and numpy output (`--ps4g`, `--npy`, `--label-bed`)

These flags let `refmap` feed the PHG ML-imputation pipeline directly, instead
of going through `mem` → BED → `phg convert-bed-to-ps4g`. Only `EXACT` and
`PLACED` reads contribute (`ONE_SIDE`/`MULTI`/`UNPLACED` carry no confident
reference position); `--kmer` mode does not currently contribute either output.

**Gametes.** Every sequence in the index belongs to a *gamete* — the sample
name taken from the sequence name up to the first `_` (e.g. `B73_chr1` →
`B73`), the same rule `refmap` already uses for its `--max-occ=-1` taxon count.
Gametes are numbered `0..N-1` in **sorted** name order, so indices are stable
and comparable across runs on the same index. This table is written out as the
`#gamete` block in the PS4G file and as `<npy>.gametes.tsv`.

**Equivalent hits.** An `EXACT` read (found verbatim in the reference) is
reported at one reference coordinate as before, but now *every* sample whose
sequence contains that exact read — the reference sample included — is
recorded as an equally-valid parent/gamete at that position. A `PLACED` read
contributes the (up to 64) carrier samples used to place it. This is what lets
the ML model see all haplotypes consistent with a read, not just the one the
walk happened to report first.

**PS4G (`--ps4g=FILE`).** Writes the [PS4G v2.0 format](https://github.com/maize-genetics/phg_v2/blob/main/docs/ps4g_specifications.md):
a `#gamete` header table (name, index, total supporting-read count) followed by
`gameteSet  refContig  refPosBinned  count` rows, one per distinct set of
gametes observed at a binned reference position (`refPosBinned = position /
--bin-size`). `refContig` is the bare contig part of the reference sequence's
own name (`B73_chr1` → `chr1`) — the same first-`_` split used for gametes,
not a `--ref-prefix`-length string trim, so it comes out clean regardless of
whether `--ref-prefix` itself includes the trailing `_` (e.g. `B73` vs `B73_`
give the same `chr1`, never a stray `_chr1`).

**numpy (`--npy=FILE`).** Writes a dense `int32` array of shape
`(n_rows, n_gametes + 2)` as a standard `.npy` v1.0 file (loadable with
`numpy.load`, no PHG/ropebwt3 dependency needed). **A row is one PS4G data
row** — one `(contig, bin, gameteSet)` observation, *not* one row per bin.
When two different gameteSets are observed at the same bin (e.g. some reads
support `{A,B}` and others support only `{C}` there), each gets its own row;
they are never summed together, because doing so would discard exactly the
co-occurrence information — which gametes were jointly supported by the same
reads — that the imputation model needs. A bin with several gameteSets
therefore appears as several rows sharing the same `(contig, bin)` (and the
same training labels, since those are per-bin, not per-gameteSet).

Column `g` is populated only for gametes in that row's set; by default the
value is the number of reads supporting that observation, or with
`--npy-binary`, `1` regardless of the count (useful for models that only care
about presence/absence rather than depth). The last two columns are diploid
training labels (gamete index of each parent copy, `-1` if unlabeled). Row
order and column identity are given by two companion TSVs written alongside
it:

* `<npy>.bins.tsv` — `row  contig  bin` (bin's genomic start = `bin *
  --bin-size`; a `(contig, bin)` pair can repeat across rows)
* `<npy>.gametes.tsv` — `gameteIndex  sampleName`

**Training labels (`--label-bed=FILE`).** A BED file with sample-name label
columns instead of scores: `chrom  start  end  sampleA  [sampleB]`. `chrom`
matches the stripped reference contig name (as in the PS4G/npy output) or,
failing that, a literal sequence name. One label column means the region is
homozygous (both diploid columns get the same gamete index); a second column
gives the other parent. Bins whose genomic start falls in no region get `-1`
in both label columns and are meant for inference, not training.

```
# labels.bed
chr1   0        20000000  B73  Oh43
chr1   20000000 40000000  B97
```

## 8. Bounding the sample size (`--target-hits`)

Simulated/real read sets easily run into the tens of millions, but a
PS4G/npy training sample doesn't need to be that large — `--target-hits=NUM`
stops reading once `refmap` has written `NUM` records with status `PLACED`
or `EXACT` (the only statuses PS4G/npy actually use), so a run that would
otherwise process the whole file can stop far short of it.

The output has **at least** `NUM` such records — every `UNPLACED`/`ONE_SIDE`/
`MULTI` record seen before the cutoff is still reported too (nothing is
filtered out) — and typically more: the read/process/write pipeline always
runs two rounds (batches) concurrently regardless of `-t` (`-t` only controls
compute parallelism *within* a round, not how many rounds overlap), so a
round or two of reading can already be committed before a round's write
makes the updated count visible to the next read. With `-K` (batch size) set
small enough to force ~1 record per round, this overshoot is a small, exact,
reproducible "+1 record" (verified by hand on a small fixture — the same run
repeated gives an identical count every time). With the **default** (large,
100,000,000-base) `-K`, expect the overshoot to be **a handful of batches**,
not a fraction of one: on the full 16M-read/25-founder NAM index with
`--target-hits=1000000` and `-t 20`, the actual run stopped at 1,889,145
PLACED+EXACT records (of 2,649,008 total records processed) — well short of
the full 16M reads, but nowhere near a tight bound. If you need a closer
bound, use a smaller `-K` (at some throughput cost, since smaller batches
mean less overlap between the read/process/write stages); the count is
always monotonic and one-directional — you will never get fewer than `NUM`.

If the whole input is exhausted without reaching `NUM` (e.g. requesting more
than actually exist), this is **not an error**: `refmap` finishes normally
(exit code 0) and prints `WARNING: --target-hits=NUM requested but the input
was exhausted after only M PLACED/EXACT records` to stderr with the actual
count `M`.

`--target-hits` is cumulative across multiple input files given on the same
command line, and is refmap-only (like `--ps4g`/`--npy`/`--label-bed`) since
`PLACED`/`EXACT` are refmap-specific statuses.
