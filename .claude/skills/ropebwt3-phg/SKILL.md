---
name: ropebwt3-phg
description: Use ropebwt3-phg (the maize-genetics fork of Heng Li's ropebwt3) to build or extend a pangenome FM-index from genome assemblies, build the liftover map (lift), screen assemblies with asmqc-fa / asmqc before indexing, call SNPs and indels for assemblies (asmqc-fa --gvcf, or asmqc-idx from an existing index) and flag regions where forced alignments give runs of false SNPs, align reads with refmap for GRITS (PS4G / npy output), pull sequence back out of an index with extract, and troubleshoot any of these. Use it whenever someone wants to index assemblies, add a genome to an index, check an assembly against a reference, call variants from assemblies without a whole-genome aligner, place reads on a reference through a pangenome, or asks what refmap / asmqc output means or why a build or run failed, in maize or any other species, even if they don't name the tool. Not for developing or changing the C code.
---

# ropebwt3-phg: pangenome index, assembly QC, read placement

ropebwt3-phg is a fork of [ropebwt3](https://github.com/lh3/ropebwt3) by Heng Li (MIT licence). It stores many
genome assemblies in one compressed FM-index and adds, on top of the original search commands:
`lift` (a map from every assembly to one reference), `refmap` (place reads on the reference, even reads
that only exist in other assemblies), `asmqc-fa` / `asmqc` (fast assembly-vs-reference QC), `asmqc-fa --gvcf` / `asmqc-idx` (variant calls per
assembly, from FASTA or from an index), and
`isa` / `extract` (read sequence back out of the index by coordinate).

```
assembly FASTAs ──asmqc-fa──▶ pass list ──build_index.sh──▶ index.fmd + .ssa + .len.gz + lift ──refmap──▶ per-read table, PS4G, npy
                  (QC, minutes)            (hours; resumable)                                   (GRITS input)
```

## Before you do anything

1. **Ask for every location; never guess.** The skill has no built-in paths. Ask the user for: the ropebwt3
   binary (or where to clone and build it), the assembly FASTAs and their names, the reference assembly's
   name, the output directory (with enough disk), and for alignment the read files. Do not search the
   filesystem for these or reuse paths from another project.
2. **Check the binary** has what the task needs (`references/building.md`, "Get and build"). The version
   string (`ropebwt3 version`) is the upstream number and does not tell you which fork features are in.
   The scripts read the binary from `ROPEBWT3` (or `ropebwt3` on `PATH`).
3. **Check the machine.** Adding one maize assembly to an index takes about 55-65 GB RAM; run one build at a
   time. Use `nproc` and `free -g` to pick a thread count and to see whether anything else is running.

## What do you want to do?

| Task | Do this | Details |
|---|---|---|
| Screen assemblies before indexing | `ropebwt3 asmqc-fa -t T --chains b.chains.tsv REF.fa A.fa B.fa > b.qc.tsv`, then `python3 scripts/asmqc_summary.py` (repo root) | `references/assembly-qc.md` |
| Call SNPs and indels for assemblies | `ropebwt3 asmqc-fa -t T --gvcf gvcf/ REF.fa A.fa B.fa > qc.tsv`, or from an index `ropebwt3 asmqc-idx --ref-prefix=REF -t T --gvcf gvcf/ INDEX.fmd [NAME ...] > qc.tsv` | `references/variant-calls.md` |
| Flag regions where aligners give runs of false SNPs | `scripts/genic-prescreen/prescreen_from_fasta.sh` or `prescreen_from_index.sh` (repo root) | `references/variant-calls.md` |
| Build an index from assemblies | `scripts/build_index.sh KEYFILE REF_NAME OUT_PREFIX THREADS` | `references/building.md` |
| Add assemblies to an index | `scripts/add_assembly.sh OLD_PREFIX NEW_PREFIX REF_NAME KEYFILE THREADS` | `references/building.md` |
| Check an index | `scripts/check_index.sh INDEX.fmd REF_NAME [LIFT]` | `references/building.md` |
| Align reads (GRITS or otherwise) | `ropebwt3 refmap --ref-prefix=REF --max-occ=-1 --lift=LIFT ...` (add `--no-tsv` when only the npy/PS4G is used) | `references/alignment.md` |
| Get sequence out of an index | `ropebwt3 isa INDEX.fmd` once, then `ropebwt3 extract ...` | `references/alignment.md` |
| Something failed or looks wrong | | `references/troubleshooting.md` |

Script paths above are relative to this skill's directory (`.claude/skills/ropebwt3-phg/`);
`scripts/asmqc_summary.py` and `scripts/genic-prescreen/` are in the repository's own `scripts/` directory.

## Rules that are easy to get wrong

- **One FASTA per assembly, contigs named `<Assembly>_<contig>`** (e.g. `B73_chr1`). Everything treats the
  text before the first `_` as the assembly, so assembly names must not contain `_`. `build_index.sh` renames
  contigs for you and refuses names with `_`.
- **The reference is chosen by name prefix** (`--ref-prefix=B73`): every contig whose name *starts with* that
  text counts as reference, so no other assembly name may start with the reference's name (`B73` and `B73x`
  cannot both be in one index).
- **An assembly cannot be removed from an index**, only added. Screen with `asmqc-fa` first, and keep the old
  index when adding (`add_assembly.sh` writes a new one).
- **An index is four files that must match**: `X.fmd`, `X.fmd.ssa`, `X.fmd.len.gz` (contig names and lengths,
  in index order) and the lift. Commands that report positions (refmap, lift, extract, sw, mem -p) need the
  `.ssa` and `.len.gz` beside the `.fmd`.
- **The lift for GRITS is `-k 50 -s 200`**, not the command's defaults (`-k 100 -s 2000`). The lift file does
  not record k and s, so keep them in the file name (the script writes `X.k50_s200.lift`) and pass the same
  values to `asmqc` (`-k 50 -s 200`) and `extract --lift-k=50`.
- **For GRITS, take the refmap command from the GRITS repository** (see `references/alignment.md`); the
  GRITS model expects its exact flag set and the founder panel it was trained on.

## Plain language

The users are usually biologists. Say what a step does and how long it will take before starting it, report
times and memory from the logs, and when something fails, quote the error line and say what it means.

## Reference files

- `references/building.md`: get and build the tool; build, check and extend an index; other species;
  measured run times, memory and disk.
- `references/assembly-qc.md`: `asmqc-fa` and `asmqc`, what the columns and flags mean, what to look for.
  Summarises the repository's `docs/asmqc-guide.md`, which is the full guide.
- `references/variant-calls.md`: SNP and indel calls per assembly (`asmqc-fa --gvcf`, `asmqc-idx`), the SNP-run
  screen, naming rules, cost, and how far to trust the results.
- `references/alignment.md`: `refmap` outputs and statuses, PS4G and npy files, GRITS, `chain`, `mem`/`sw`,
  and `isa`/`extract`/`get`.
- `references/troubleshooting.md`: failures seen in practice and how to fix them.

The repository's `README.md` and `docs/` (index: `docs/README.md`) are the primary documentation; if this skill and the binary's own
usage text (`ropebwt3 <command>` with no arguments) disagree, trust the usage text and fix the skill.
