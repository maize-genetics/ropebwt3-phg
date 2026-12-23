# Getting the tool and building a pangenome index

## Get and build

```sh
git clone https://github.com/maize-genetics/ropebwt3-phg
cd ropebwt3-phg
git checkout <branch>      # the branch this skill came from has every command described here
make                       # needs gcc and zlib; "make omp=0" if the compiler has no OpenMP (e.g. macOS clang)
                           # x86-64 and ARM (Apple silicon, aarch64 Linux); sh build-omp.sh for OpenMP with Apple clang
make test                  # optional: unit and end-to-end tests on small fixtures
```

The binary is `./ropebwt3`. Set `ROPEBWT3=/path/to/ropebwt3-phg/ropebwt3` for the scripts (or put it on `PATH`).

**Confirm the build has what you need.** `ropebwt3 version` prints the upstream version number and does
not identify the fork's features. Check the command list and option lists instead:

```sh
ropebwt3 2>&1 | grep -E '^ +(refmap|lift|asmqc|asmqc-fa|isa|extract) '   # the fork's commands
ropebwt3 refmap 2>&1 | grep -E -- '--lift-chain-interp|--err-noclip'    # options used by GRITS
ropebwt3 extract 2>&1 | grep -- '--lift-k'                              # projection through a lift
```

A missing command or option means the checkout is older than the feature: update it and rebuild.

Full documentation in the repository: `docs/build.md` (build, extend, check, every option, measured times) and
`docs/lift.md`.

## What an index is

| File | What it is | Made by |
|---|---|---|
| `X.fmr` | dynamic BWT; assemblies can be added to it | `ropebwt3 build -bo` |
| `X.fmd` | static BWT used for searching (faster to load, can be memory-mapped with `-M`) | `ropebwt3 build -i X.fmr -do X.fmd` |
| `X.fmd.ssa` | sampled suffix array: turns matches into positions | `ropebwt3 ssa -s 8` |
| `X.fmd.len.gz` | contig names and lengths, tab-separated, gzipped, **in the order the assemblies were added** | a script (awk or `seqtk comp`) |
| `X.k50_s200.lift` | anchors from every assembly to the reference: lets `refmap`, `asmqc` and `extract --lift` translate positions | `ropebwt3 lift --ref-prefix=REF -k 50 -s 200` |
| `X.fmd.isa` (optional) | entry points for fast `extract` | `ropebwt3 isa X.fmd` |

Each contig is stored on both strands (so the BWT holds 2 sequences per contig).

## Build an index: `scripts/build_index.sh`

Ask the user for: the FASTA of every assembly and the name to use for it, which one is the reference, the
output prefix (a directory with enough disk; see the numbers below), and how many threads to use.

1. **Screen the assemblies first** with `asmqc-fa` (`assembly-qc.md`). An index cannot have an assembly
   removed; a bad assembly means rebuilding from scratch.
2. **Write a keyfile**: one line per assembly, FASTA path then name, separated by a tab or spaces.
   The reference goes on the first line. Names: letters, digits, `.`, `+`, `-`; **no `_`**; no name may
   start with the reference's name.

   ```
   /data/asm/B73.fa.gz      B73
   /data/asm/Oh43.fa        Oh43
   /data/asm/Mo17_v2.fa     Mo17
   ```
3. **Run it**, in the background for real genomes (it takes hours), and keep the log:

   ```sh
   ROPEBWT3=/path/to/ropebwt3 nohup scripts/build_index.sh keyfile.tsv B73 /data/pan/maize25 30 > build.log 2>&1 &
   ```

What it does, in order (each finished step leaves a marker in `OUT_PREFIX.build/`, so **re-running the same
command resumes** after a crash, a kill or a reboot without redoing finished steps):

1. Checks every input before building anything: names, readable files, sequence lines contain only
   `ACGTN` (upper or lower case), contig names unique, headers either all or none already `<Name>_...`.
2. Renames each assembly's contigs to `<Name>_<contig>` (the header text after the first word is dropped;
   contigs that already carry the prefix are kept) and records the contig lengths.
3. Adds the assemblies **one at a time** in keyfile order (`ropebwt3 build -t T -i previous.fmr -bo next.fmr
   asm.fa`). A single `build` over all FASTAs gives the same index (checked on test data), but one at a time
   lets a stopped build resume from the last finished assembly.
4. Converts to `.fmd`, writes `.fmd.len.gz` (same order), builds the suffix array (`ssa -s 8`), builds the
   lift (`lift --ref-prefix=REF -k 50 -s 200`) from the renamed reference FASTA.
5. Runs `check_index.sh`.

Outputs: `OUT.fmr` (keep it for adding assemblies), `OUT.fmd`, `OUT.fmd.ssa`, `OUT.fmd.len.gz`,
`OUT.k50_s200.lift`, and `OUT.build/` (logs per step in `logs/`, the renamed reference FASTA in `renamed/`,
which `add_assembly.sh` reuses). Renamed copies of the other assemblies are deleted once added
(`KEEP_RENAMED=1` keeps them). Options by environment variable: `SSA_RATE` (default 8), `LIFT_K` / `LIFT_S`
(50 / 200), `NO_LIFT=1`.

The script refuses to resume if the keyfile has changed since the first assembly was added; to add more
assemblies to a finished index use `add_assembly.sh`.

### The same steps by hand

```sh
# rename (one file per assembly; headers like ">chr1 ...")
for a in B73 Oh43 Mo17; do sed "s/^>\([^ \t]*\).*/>${a}_\1/" $a.fa > ${a}_renamed.fa; done
# add one at a time, reference first
ropebwt3 build -t30 -bo pan.fmr B73_renamed.fa
for a in Oh43 Mo17; do ropebwt3 build -t30 -i pan.fmr -bo tmp.fmr ${a}_renamed.fa && mv tmp.fmr pan.fmr; done
# static index, names + lengths (same order), suffix array, lift
ropebwt3 build -i pan.fmr -do pan.fmd
for a in B73 Oh43 Mo17; do
  awk '/^>/{if(n!="")print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}END{print n"\t"l}' ${a}_renamed.fa
done | gzip > pan.fmd.len.gz
ropebwt3 ssa -t30 -s8 -o pan.fmd.ssa pan.fmd
ropebwt3 lift --ref-prefix=B73 -k 50 -s 200 -t30 -o pan.k50_s200.lift pan.fmd B73_renamed.fa
```

On small test genomes the script's `.fmr`, `.fmd`, `.ssa`, `.len.gz` and lift were byte-identical to these
commands, and to a single `ropebwt3 build -do pan.fmd B73_renamed.fa Oh43_renamed.fa Mo17_renamed.fa`.

## Check an index: `scripts/check_index.sh`

```sh
scripts/check_index.sh /data/pan/maize25.fmd B73 /data/pan/maize25.k50_s200.lift
```

PASS / WARN / FAIL lines for: the files are there (and the `.ssa` / `.len.gz` / lift are not older than the
`.fmd`); `ropebwt3 stat` agrees with `.len.gz` (2 sequences per contig, total length); every contig is
`<Assembly>_<contig>`; names unique; reference present and first; no other assembly name starts with the
reference's name; a table of assemblies in index order with contig counts and Mb. With a lift it also reads a
150 bp piece of the reference and of the last assembly back out with `extract` and places them with `refmap`:
the reference piece must come back `EXACT` at its own position. That test loads the index (RAM about the
size of `.fmd` + `.ssa`); `SMOKE=0` skips it.

Manual equivalents: `ropebwt3 stat -M X.fmd` (sequences, symbols, base counts);
`zcat X.fmd.len.gz | cut -f1 | sed 's/_.*//' | uniq -c` (contigs per assembly, in order).

## Add assemblies later: `scripts/add_assembly.sh`

```sh
scripts/add_assembly.sh /data/pan/maize25 /data/pan/maize26 B73 new_assemblies.tsv 30
```

- The keyfile lists only the new assemblies. They are added after the existing ones.
- It starts from `OLD.fmr` if present, otherwise from `OLD.fmd` (`ropebwt3 build -i OLD.fmd -bo ...` works
  too; both gave the identical index in a test). Then it writes a new `.fmd`, `.ssa`, `.len.gz` (old list +
  new contigs) and a new lift.
- The old index is not changed, so you can go back if an added assembly turns out to be bad.
- The lift needs the reference FASTA: it is taken from `OLD.build/renamed/` when the old index was built by
  `build_index.sh`; otherwise set `REF_FASTA=/path/to/B73.fa` (raw or already renamed).
- The suffix array and lift are rebuilt for the whole index, so adding is not much faster than the last
  steps of a full build (see the numbers below). It refuses a name that is already in the index.
- Anything that depends on the set or order of assemblies (for example a GRITS model trained on a fixed
  founder panel) will not work with the new index.

## Other species

Nothing is maize-specific. Use the same steps with that species' reference name, e.g. keyfile first line
`/data/tomato/Heinz1706.fa  Heinz1706`, then `build_index.sh keyfile.tsv Heinz1706 /data/tomato/pan 16`, and
`--ref-prefix=Heinz1706` in every later command. Things to check: assembly names without `_` and none starting
with the reference name; for `asmqc-fa`, chromosomes are recognised by name (`chr1`, `Chr01`, `1`, ...;
see `assembly-qc.md`) and other sequences count as scaffolds. The `-k 50 -s 200` lift and the timings below
were chosen and measured in maize only. For GRITS, see `alignment.md`: the model is tied to its training panel.

## Measured run times, memory and disk

Measured on one 64-core server with maize assemblies (~2.3 Gb each), 30 threads. Other machines and
genomes will differ; scale roughly with genome size.

| Step | Time | Memory |
|---|---|---|
| add one assembly to the index | 12-15 min, steady from the 1st to the 88th genome | ~55-65 GB |
| `.fmr` -> `.fmd` | under a minute | |
| `ssa -s 8` | ~45 min for 25 genomes, ~2 h for 88 | |
| `lift -k 50 -s 200` | ~4 min (25 genomes), ~8 min (88) | |
| whole index | ~7 h for 25 genomes, ~21 h for 88 | |
| `asmqc-fa`, per assembly | a few minutes | ~8 GB |
| `refmap`, 1x maize sample, 8 threads | ~20 min on a 25-35 genome index; 35-75 min on 88 genomes | 14-17 GB; ~36 GB on 88 genomes |

Disk: about 0.12 GB per genome for the `.fmd` plus about 0.14 GB per genome for the `.ssa`; the `.fmr` was about the
size of the `.fmd` on test data; during the build, one renamed copy of the assembly being added (and the reference's).

Do not run several builds (or a build and other large jobs) at the same time unless the machine has the
memory for all of them: each addition needs the 55-65 GB above.
