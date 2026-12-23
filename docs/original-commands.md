# The original ropebwt3 search commands: options, and the fork's paired-end mode

The original commands (`mem`, `sw`, `hapdiv`, `suffix`, `kount`, `get`, `fa2kmer`, and the construction commands
on [build.md](build.md)) work as in Heng Li's ropebwt3; their description is the original README text, reproduced
in [the README](../README.md#original-ropebwt3-commands). This page lists every option, from each command's usage
text, and describes the one addition the fork makes to them: paired-end input for `mem` and `sw`.

These commands report matches against every genome in the index. They do not translate positions to a reference;
that is what [`refmap`](refmap.md) and [`chain`](chain.md) are for.

## Options shared by the search commands

`mem`, `sw`, `hapdiv`, `refmap` and `chain` share these (defaults as printed by `mem` and `sw`):

| Option | Meaning [default] |
|---|---|
| `-t INT` | threads [4] |
| `-p INT` | output up to INT positions; needs `.ssa` and `.len.gz` [0] |
| `-L` | one sequence per line in the input |
| `-K NUM` | query batch size [100m] |
| `-M` | memory-map the FMD |

## `mem`: super-maximal exact matches

`ropebwt3 mem [options] <idx.fmd> <seq.fa> [...]`. Output: query name, start, end, number of hits (and positions
with `-p`).

| Option | Meaning [default] |
|---|---|
| `-l INT` | minimum MEM length [31] |
| `-c INT` | minimum interval size [1] |
| `--old-mem` | use the original MEM algorithm (for testing) |
| `--gap=NUM` | output regions of at least NUM bp not covered by MEMs [0] |
| `--cov` | output breadth of coverage |
| `--paired` | mate pairs (below); needs `-p` |
| `--pe-isize=MEAN,SD`, `--pe-slack=NUM` | `--paired`: fixed insert size [estimated]; slack [0] |

## `sw`: local alignment (revised BWA-SW), PAF output

`ropebwt3 sw [options] <idx.fmd> <seq.fa> [...]`.

| Option | Meaning [default] |
|---|---|
| `-N INT` | keep up to INT hits per DAWG node (effectively the band width) [25] |
| `-m INT` | minimum alignment score [30] |
| `-A INT` | match score [1] |
| `-B INT` | mismatch penalty [3] |
| `-O INT` | gap open penalty [5] |
| `-E INT` | gap extension penalty; a k-long gap costs O+k·E [2] |
| `-C NUM` | size of the ranking cache [65536] |
| `-y INT` | ignore secondary hits scored INT lower than the best [-1] |
| `-e` | end-to-end mode (forces `-k 1`) |
| `-j INT` | minimum MEM length to initiate alignment [0] |
| `-k INT` | require an INT-mer match at the end of the alignment [11] |
| `-b` | align both strands (with `--all-e2e`) |
| `-u` | write unmapped queries to PAF |
| `--seq` | write the reference sequence to the `rs` tag |
| `--all-e2e` | write all end-to-end hits in a compact format (forces `-e`) |
| `-g INT` | cap the number of `--all-e2e` hits at INT (forces `--all-e2e`) |
| `--no-ssa` | ignore the sampled suffix array |
| `--paired` | mate pairs (below); needs a large `-p` |
| `--pe-isize=MEAN,SD`, `--pe-slack=NUM` | `--paired`: fixed insert size [estimated]; slack [0] |

## `hapdiv`: haplotype diversity with sliding k-mers

`ropebwt3 hapdiv [options] <idx.fmd> <seq.fa> [...]`: `-a INT` annotate sliding INT-mers [101], `-w INT` step [50],
and the alignment options of `sw` (`-N -m -A -B -O -E -C -y`, same defaults). Output columns are described in the
[README](../README.md#e2e).

## Other original commands

| Command | Usage and options |
|---|---|
| `suffix` | `suffix [-L] <idx.fmd> <seq.fa> ...`: find the longest matching suffix |
| `kount` | `kount [-k INT k-mer length, 51] [-m INT minimum occurrence, 100] <in1.fmd> [in2.fmd ...]`: count high-occurrence k-mers |
| `fa2kmer` | `fa2kmer [-k INT k-mer size, 151] [-w INT step, 50] <seq.fa> ...`: extract k-mers from FASTX |
| `get` | `get <idx.fmd> <int> ...`: retrieve the i-th sequence of the BWT |
| `version` | print the version number (the upstream number; it does not identify the fork's features) |

## Paired-end `mem` and `sw` (fork addition)

### <a name="mem-paired"></a>Paired-end `mem` (`--paired`)

`mem --paired -p INT` takes the same inputs as [`refmap --paired`](refmap.md#paired-end-reads---paired): R1 and R2
files, or one interleaved file. Each SMEM hit implies where the whole read starts on that contig. Two mates are concordant on a contig when they hit it on
opposite strands with implied starts within the insert size. In a pangenome, the concordant
contigs are the assemblies that carry the whole fragment. A concordant pair (`CONC`) prints only
its concordant positions; `DISC`, `SOLO` and `NONE` pairs print everything. Every row gets a
trailing class column.

One exception: if a mate's longest SMEM has more occurrences than `-p` located, that mate's hits
are only a sample. It cannot rule out its partner's hits, so the partner keeps all of its
positions. The insert size is estimated from mates with whole-read SMEMs, or set with
`--pe-isize`. `--pe-slack` defaults to 0 here, because SMEM positions are exact.

**With `--paired`, raise `-p` well above what you would use single-end.** `-p` caps how many
occurrences of each SMEM are located. In a pangenome, even a low-copy repeat exceeds a small cap.
The located positions are then only a sample, which often misses the read's true locus, and the
mate can't confirm the locus. Pairing is what makes a large `-p` affordable: the concordance
filter prunes a repetitive read's extra copies down to the one next to its mate, so founder sets
don't grow. `-p` keeps its usual default (`--paired` without `-p` is an error). Measured on 500k
simulated 150 bp pairs from an in-panel maize line, 25-genome index, 16 threads:

| `-p` | true founder at true locus | mean founder set | wrong B73 placement | discordant pairs | wall time |
|---|---|---|---|---|---|
| 128 | 91.4% | 9.1 | 3.8% | 29.5k | 77 s |
| 1024 | **96.2%** | **8.8** | **1.8%** | 8.9k | 171 s |

At `-p 128`, reads whose longest SMEM was only partly located caused 7.3 of the 8.5 pp of misses;
fully located reads miss 1.3% of the time. **Start with `-p 1024`.** Go higher only if many reads
are still capped: in a single-end run, compare column 4 (the SMEM's occurrence count) with column 5
(positions located). In paired `CONC` rows, column 5 counts only the concordant positions. The cost is time and output size; memory barely changes (about 9 GB).

`DISC` pairs, whose mates have no concordant contig, are printed and labelled rather than
dropped. Filtering them downstream works like minimap2's proper-pair filter: wrong B73
placements fall from 1.8% to 1.5% of reads, at the cost of 1.5% of reads in-panel and 5% for a
held-out line (whose divergence from every founder yields more discordant pairs).

```sh
ropebwt3 mem --paired -p 1024 -t 16 pan.fmd R1.fq R2.fq > pe.mem.tsv
```

### <a name="sw-paired"></a>Paired-end `sw` (`--paired`)

`sw --paired -p INT` uses the same inputs and the same per-assembly concordance as
[`mem --paired`](#mem-paired). Each PAF hit's located positions imply where the whole read starts on each
contig. Two mates are concordant on a contig when they hit it on opposite strands with implied
starts within the insert. A `CONC` pair's lines keep only concordant positions: a concordant
one becomes the primary (columns 6–9) and the rest go in `ap:Z`. A hit left with none is
dropped. `rh:i` still reports the hit's full occurrence count. Every line gets a `pe:Z:` tag
(`CONC`/`DISC`/`SOLO`/`NONE`); `DISC` pairs keep all their positions.

**Use a large `-p`; start with `-p 1024`.** In `sw`, `-p` is a per-read *budget* of positions,
and `-p 0` (the default) locates just one occurrence per hit. A mate whose best hit was only
partly located cannot veto its partner's positions. `--paired` without `-p` is an error, and so
is `--paired` with `--all-e2e`. `--pe-slack` defaults to 0.

Measured on 500k simulated 150 bp pairs, `-p 1024`, 16 threads. For an in-panel line, the true
founder was at the true locus for 96.69% of reads single-end and 96.64% paired. Mean founder set
fell from 12.0 to 8.7 assemblies, and wrong B73 placements from 4.2% to 1.8% of reads. Dropping
`DISC` pairs gives 97.95% locus precision and 1.33% wrong B73, at the cost of 2.5% of reads
(8.4% for a held-out line). Runtime is about 240 s per 500k pairs and 17–20 GB RAM, about 1.4×
slower than `mem --paired`.

```sh
ropebwt3 sw --paired -p 1024 -t 16 pan.fmd R1.fq R2.fq > pe.paf
```

More measurements, and the comparison with minimap2: [paired-end/PLAN.md](paired-end/PLAN.md).
These numbers were measured before the refmap speed-up; `mem` and `sw` output is unchanged by it.
