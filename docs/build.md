# Building a pangenome index: `build`, `ssa`, `.len.gz`, `merge`, `check_index.sh`

This page covers making the index that every other command reads, adding genomes to it later, and checking
it. The lift file, which most of the added commands also need, has its own page: [lift.md](lift.md).

## What an index is

An index is a set of files with one common name (`pan` below). Keep them together and never mix files from
two builds.

| File | What it is | Made by | Needed by |
|---|---|---|---|
| `pan.fmr` | dynamic BWT: genomes can be added to it | `build -bo` | `build -i` (adding genomes) |
| `pan.fmd` | static BWT used for searching (faster to load; can be memory-mapped with `-M`) | `build -do`, or `build -i pan.fmr -do` | every search command |
| `pan.fmd.ssa` | sampled suffix array: turns a match into a position | `ssa` | anything that reports positions: `refmap`, `chain`, `lift`, `isa`, `extract`, `asmqc-idx`, `sw` PAF, `mem -p` |
| `pan.fmd.len.gz` | contig names and lengths, tab-separated, gzipped, **in the order the genomes were added** | a one-line script (below) | the same commands as `.ssa` |
| `pan.k50_s200.lift` | anchors from every assembly to the reference | `lift` ([lift.md](lift.md)) | `refmap`, `chain --lift`, `asmqc`, `extract --lift` |
| `pan.fmd.isa` (optional) | entry points for reading sequence out of the index | `isa` ([extract.md](extract.md)) | `extract`, `asmqc-idx` (both rebuild it in memory if absent) |

Each contig is stored on both strands, so contig *i* (0-based, in `.len.gz` order) is sequence 2*i* in the BWT
and its reverse complement is 2*i*+1.

## Naming rules (read before building)

- **One FASTA per assembly, contigs named `<Assembly>_<contig>`** (for example `B73_chr1`, `Oh43_chr1`). Every
  command treats the text before the first `_` as the assembly (also called taxon or gamete), so assembly
  names must not contain `_`.
- **The reference is chosen by name prefix** (`--ref-prefix=B73`): every contig whose name starts with that text
  is reference. No other assembly name may start with the reference's name (`B73` and `B73x` cannot share an
  index).
- **An assembly cannot be removed from an index**, only added. Screen candidates first with `asmqc-fa`
  ([asmqc-guide.md](asmqc-guide.md)).
- Sequence lines may contain only `A`, `C`, `G`, `T` and `N` (either case). Other IUPAC codes or stray text stop
  the build part-way; the skill's `build_index.sh` checks for this before it starts.

## Step by step

```sh
# 1. rename contigs to <Assembly>_<contig> (one file per assembly; headers like ">chr1 ...")
for a in B73 Oh43 Mo17; do sed "s/^>\([^ \t]*\).*/>${a}_\1/" $a.fa > ${a}_renamed.fa; done

# 2. BWT: all at once ...
ropebwt3 build -t 16 -do pan.fmd B73_renamed.fa Oh43_renamed.fa Mo17_renamed.fa
#    ... or one assembly at a time (lets a stopped build resume, and keeps pan.fmr for later additions)
ropebwt3 build -t 16 -bo pan.fmr B73_renamed.fa
for a in Oh43 Mo17; do ropebwt3 build -t 16 -i pan.fmr -bo tmp.fmr ${a}_renamed.fa && mv tmp.fmr pan.fmr; done
ropebwt3 build -i pan.fmr -do pan.fmd

# 3. names + lengths, in the same order as the build
cat B73_renamed.fa Oh43_renamed.fa Mo17_renamed.fa | seqtk comp | cut -f1,2 | gzip > pan.fmd.len.gz
#    (no seqtk: awk '/^>/{if(n!="")print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}END{print n"\t"l}')

# 4. sampled suffix array (one position per 2^8 = 256 bases)
ropebwt3 ssa -t 16 -s 8 -o pan.fmd.ssa pan.fmd

# 5. lift (see lift.md) and, optionally, extraction entry points (see extract.md)
ropebwt3 lift --ref-prefix=B73 -k 50 -s 200 -t 16 -o pan.k50_s200.lift pan.fmd B73_renamed.fa
ropebwt3 isa pan.fmd
```

One `build` over all FASTAs and one-at-a-time additions give the same index (checked on test data by the
skill's scripts, which are byte-identical to these commands).

**Scripted, resumable version.** The Claude Code skill in this repository has scripts that do all of the above
with input checks and resume after a crash: `.claude/skills/ropebwt3-phg/scripts/build_index.sh KEYFILE REF_NAME
OUT_PREFIX THREADS` (keyfile = one `fasta<TAB>name` line per assembly, reference first). They are plain bash
and can be run without Claude; see [the skill's building notes](../.claude/skills/ropebwt3-phg/references/building.md).

## Adding assemblies to an existing index

```sh
ropebwt3 build -t 16 -i pan.fmr -bo pan2.fmr New1_renamed.fa New2_renamed.fa   # or -i pan.fmd
ropebwt3 build -i pan2.fmr -do pan2.fmd
( zcat pan.fmd.len.gz; cat New1_renamed.fa New2_renamed.fa | seqtk comp | cut -f1,2 ) | gzip > pan2.fmd.len.gz
ropebwt3 ssa -t 16 -s 8 -o pan2.fmd.ssa pan2.fmd
ropebwt3 lift --ref-prefix=B73 -k 50 -s 200 -t 16 -o pan2.k50_s200.lift pan2.fmd B73_renamed.fa
```

New assemblies go after the existing ones. The suffix array and the lift must be rebuilt for the whole index,
so adding is not much faster than the last steps of a full build. Keep the old index until the new one checks
out. Anything tied to the set or order of assemblies (for example a GRITS model trained on a fixed founder
panel) will not work with the new index. Scripted: `.claude/skills/ropebwt3-phg/scripts/add_assembly.sh`.

`ropebwt3 merge` joins whole FMR files instead (`merge -t 8 -o out.fmr base.fmr other1.fmr ...`).

## Checking an index: `check_index.sh`

```sh
.claude/skills/ropebwt3-phg/scripts/check_index.sh pan.fmd B73 pan.k50_s200.lift
```

It prints PASS / WARN / FAIL lines for: the files exist and the `.ssa`, `.len.gz` and lift are not older than
the `.fmd`; `ropebwt3 stat` agrees with `.len.gz` (two sequences per contig, same total length); every contig is
`<Assembly>_<contig>`, names are unique, the reference is present and first, and no other assembly name starts
with it; a table of assemblies with contig counts and Mb. With a lift it also reads a 150 bp piece of the
reference and of the last assembly back out with `extract` and places them with `refmap`: the reference piece
must come back `EXACT` at its own position (`SMOKE=0` skips this; it loads the index).

> On develop the script can stop with exit status 141 on an index with a large `.len.gz` (a `head -1` under
> `set -o pipefail`; seen on a 112-assembly index whose files were fine). A fix is open in PR #14.

By hand: `ropebwt3 stat -M pan.fmd` (sequences, symbols, base counts) and
`zcat pan.fmd.len.gz | cut -f1 | sed 's/_.*//' | uniq -c` (contigs per assembly, in index order).

## Options

From `ropebwt3 <command>` with no arguments.

### `build`

| Option | Meaning [default] |
|---|---|
| `-m NUM` | batch size [7G] |
| `-t INT` | total number of threads [4] |
| `-p INT` | threads for sais; runs sais and merging together (more RAM) [0] |
| `-l INT` | leaf block size in the B+-tree [512] |
| `-n INT` | maximum children per internal node [64] |
| `-2` | use the ropebwt2 algorithm (libsais by default) |
| `-s` | build the BWT in reverse lexicographical order (RLO; forces `-2`) |
| `-r` | build the BWT in RCLO (forces `-2`) |
| `-i FILE` | read an existing index from FILE and add to it |
| `-L` | one sequence per line in the input |
| `-F` | no forward strand |
| `-R` | no reverse strand |
| `-o FILE` | output file [stdout] |
| `-d` | write the FMD (fermi-delta) format |
| `-b` | write the FMR (ropebwt) format |
| `-e` | write the BRE format |
| `-T` | write the index in Newick format (debugging) |
| `-S FILE` | save the current index to FILE after each input file |

### `ssa`

| Option | Meaning [default] |
|---|---|
| `-t INT` | threads [4] |
| `-s INT` | keep one suffix-array value per 2^INT bases [8] |
| `-o FILE` | output [stdout] |

The `.ssa` is about 64·(*n*/2^*s* + *m*) bits, *n* = BWT length, *m* = number of sequences. A denser sample (`-s 6`)
makes `refmap` locate faster at the cost of memory; measurements in [refmap-speed.md](refmap-speed.md#memory).

### `merge`, `stat`, `get`, `plain2fmd`, `fa2line`

| Command | Usage and options |
|---|---|
| `merge` | `merge [-t INT threads, 1] [-o FILE output FMR] base.fmr other1.fmr ...` |
| `stat` | `stat [-M] idx.fmd`: basic statistics (`-M` memory-maps) |
| `get` | `get idx.fmd INT ...`: print the INT-th sequence of the BWT (contig *i* is 2*i*, see above) |
| `plain2fmd` | `plain2fmd [-o out.fmd] in.txt`: plain-text BWT to FMD (used with grlBWT, see the [README](../README.md#build)) |
| `fa2line` | `fa2line [-R no reverse strand] seq.fa ...`: FASTX to one sequence per line |

## Measured run times, memory and disk

All on one shared 64-core server (2 x 32-core AMD EPYC 9355), from the build logs. Other machines and genomes will
differ; time scales roughly with genome size.

| Index | Step | Threads | Wall time | Peak memory |
|---|---|---|---|---|
| maize, 88 assemblies (~2.1-2.4 Gb each) | add one assembly (`build -i ... -bo`), genomes 63-88 | 30 | 12-15 min each | 64.6 GB (peak of the whole adding run) |
| | `.fmr` to `.fmd` | 1 | ~1 min | |
| | `ssa -s 8` | 30 | 1 h 55 min | 23 GB |
| | `lift -k 50 -s 200` | 16 | 7 min 46 s | 31 GB |
| | `isa` | 1 | 18 s | |
| cassava, 112 assemblies (79.5 Gb in total) | add one assembly | 16 | 3 min 01 s mean (2:23-3:26), flat from the 2nd to the 112th | 17.3 GB (whole adding run) |
| | `.fmr` to `.fmd` | 1 | 14 s | 5.3 GB |
| | `ssa -s 8` | 32 | 44 min | 7.7 GB |
| | `lift -k 50 -s 200` | 32 | 1 min 23 s | 10.6 GB |
| | `isa` | 1 | 7 s | 0.45 GB |
| | whole build including checks | | 6 h 29 min | |
| maize, 6 NAM founders (13.25 GB FASTA), one `build -d -t20 -p20 -m60G` | `build` | 20 | 50 min 53 s | 42.5 GiB |
| | `ssa -s 8` | 20 | 14 min 43 s | 3.6 GiB |

Disk:

| Index | `.fmd` | `.fmd.ssa` | `k50_s200.lift` | `.isa` | `.fmr` |
|---|---|---|---|---|---|
| maize, 88 assemblies | 10.6 GB | 12.2 GB | 4.3 GB | 0.58 GB | |
| cassava, 112 assemblies | 3.07 GB | 4.97 GB | 1.67 GB | 0.24 GB | 2.81 GB |
| maize, 6 NAM founders | 2.63 GB | 0.82 GB | | | |

Do not run several builds at the same time unless the machine has the memory for all of them.

## Building with grlBWT, and other build modes

The original ropebwt3 build modes (short reads with `-r`, concatenated small files, grlBWT for very large inputs)
are described in the original README text, reproduced in [the README](../README.md#build).
