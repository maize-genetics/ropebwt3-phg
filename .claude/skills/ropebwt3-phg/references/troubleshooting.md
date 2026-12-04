# Troubleshooting

Start with the exact error line (the scripts keep one log per step in `OUT_PREFIX.build/logs/`) and
`scripts/check_index.sh INDEX.fmd REF [LIFT]`, which catches most index problems in one go.

## Stray characters in a FASTA (anything other than A, C, G, T, N)

IUPAC codes (`R`, `Y`, `K`, ...), `*`, `-`, digits or Windows line endings (`\r`) in a sequence line. They have
stopped long index builds in practice, and where they do not, the build silently turns each one into `N`
(this is what `ropebwt3 build` did with `R`, `*` and `\r` in a test), so the index no longer matches the
FASTA. `build_index.sh` checks every FASTA before building anything and stops with the offending lines.

Check a file yourself (prints the first 5 bad lines with their line numbers; nothing printed = clean):

```sh
gzip -cdf asm.fa.gz | LC_ALL=C awk '!/^>/ && /[^ACGTNacgtn]/ {print NR": "substr($0,1,80); if (++n == 5) exit}'
```

Fix by converting them to `N` (and removing `\r`), after deciding that is acceptable for this assembly:

```sh
gzip -cdf asm.fa.gz | tr -d '\r' | LC_ALL=C sed '/^>/!s/[^ACGTNacgtn]/N/g' > asm.clean.fa
```

Then point the keyfile at the cleaned file and re-run the same `build_index.sh` command (allowed as long as no
assembly has been added yet).

## The binary is too old (or not the fork)

Symptoms: `ERROR: unknown option` (an option the build does not have), `ERROR: unknown command 'asmqc-fa'`,
or the scripts' message "this ropebwt3 has no 'lift' command". `ropebwt3 version` does not help (it is the
upstream number). Check with the commands in `building.md` ("Confirm the build has what you need"), update the
checkout (`git pull`, right branch), `make`, and point `ROPEBWT3` at the new binary. Several builds may exist on
one machine: print `which ropebwt3` / `echo $ROPEBWT3` to see which one runs.

## Missing `.ssa` or `.len.gz` next to the `.fmd`

Errors: `refmap needs the sampled suffix array (.ssa) and sequence names (.len.gz)`, `lift needs .ssa and
.len.gz`. The files must be named exactly `X.fmd.ssa` and `X.fmd.len.gz` and sit beside `X.fmd` (copying only
the `.fmd` is a common cause). Copy them along, or rebuild: `ropebwt3 ssa -t T -s 8 -o X.fmd.ssa X.fmd`; the
`.len.gz` must list the contigs **in the order the assemblies were added** (see `building.md`). A `.len.gz`
from a different index or order gives wrong names and positions, or errors such as `the .len.gz does not
match the .ssa`; `check_index.sh` compares it with the BWT.

## `refmap needs --lift=FILE`

`refmap` will not run without a lift. Build one (`ropebwt3 lift --ref-prefix=REF -k 50 -s 200 -t T -o
X.k50_s200.lift X.fmd REF_renamed.fa`) or ask the user where theirs is. Make sure it was built for **this**
index (same assemblies and order): rebuild it after adding assemblies.

## Out of memory, or the build was killed

Symptoms: a build step exits with 137 or "Killed", the log just stops, `dmesg` mentions the OOM killer, or the
machine became unresponsive. Adding one maize assembly needs ~55-65 GB; two builds at once need twice that.
Check `free -g` and what else is running (`top`, other users), run one build at a time, then re-run the same
`build_index.sh` / `add_assembly.sh` command: it resumes at the assembly that failed.

## Contig names with the wrong prefix

Symptoms: `ERROR: no sequence name starts with 'B73'` (the reference name differs from `--ref-prefix`, or the
contigs were never renamed); in PS4G / npy output, assemblies called `chr1`, `scaffold` or similar (contigs not
prefixed with the assembly name); `X of Y sequences marked as reference` in the refmap log is larger than the
reference's contig count (another assembly's name starts with the reference name, e.g. `B73` and `B73x`); or
one assembly split into two names (some contigs `Oh43_...`, others `OH43_...`).

The names are not stored in the BWT, only in `X.fmd.len.gz`. If the order and lengths are right and only names
are wrong, write a corrected `.len.gz` (same rows, same order, same lengths, new names), keep the old one, then
rebuild the lift (needed when the reference's contigs or the reference/assembly prefixes change) and run
`check_index.sh`. If assemblies are missing or in the wrong order, rebuild the index.

## An assembly's chromosomes are swapped in the index (found by `asmqc`)

`asmqc` on the index's lift shows a line with `frac_mapped` near 0 and the chromosome's length in
`other_chr_bp` for two chromosomes (`assembly-qc.md`), e.g. its `chr1` carries the reference's chr2 and the
other way round. Because names live only in `.len.gz`, swapping those two names there (each row keeps its own
length) fixes the labels without rebuilding. In a test with two swapped chromosomes, the lift built after the
change was byte-identical to the one before (the line is not the reference), and `asmqc` then showed the line
as fully syntenic. Afterwards: re-run `asmqc` and `check_index.sh`; keep the original `.len.gz`; correct the
source FASTA too, so the next rebuild is right. If the swapped line is the reference, rebuild the lift.

```sh
cp X.fmd.len.gz X.fmd.len.gz.orig
zcat X.fmd.len.gz.orig | awk -F'\t' -v OFS='\t' -v a=Line_chr1 -v b=Line_chr2 \
  '$1==a{$1=b; print; next} $1==b{$1=a; print; next} {print}' | gzip > X.fmd.len.gz
```

(Substitute the real names; `Line` stands for the assembly name.)

## Other things that look wrong

- **Many reads `UNPLACED` or `MULTI`**: `MULTI` is expected for repeats (maize is repeat-rich). Many
  `UNPLACED` reads mean the reads are not from these genomes (other species, contamination, adapters) or
  the lift does not belong to this index.
- **`asmqc-fa` reports almost everything on scaffolds**: chromosome names are not recognised; rename them
  to `chr1`, `chr2`, ... (`assembly-qc.md`).
- **`asmqc` numbers look odd on an index**: pass the `-k` / `-s` the lift was built with (`-k 50 -s 200` for a
  GRITS lift); the defaults (`-k 100 -s 2000`) are for a different lift.
- **`build_index.sh` refuses to resume ("differs from the one this build started with")**: the keyfile, the
  reference name or the base index changed after assemblies were added. Use the original keyfile, or
  `add_assembly.sh` for new assemblies, or delete `OUT_PREFIX.build/` and the `OUT_PREFIX.*` files to start over.
