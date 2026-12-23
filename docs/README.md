# Documentation index

Start with the repository [README](../README.md). The pages below go into depth; the order follows the README.

## User documentation

| Section | Page | What it covers |
|---|---|---|
| 1. Index | [build.md](build.md) | `build`, `ssa`, `.len.gz`, adding assemblies, `merge`, `check_index.sh`, file formats, every option, measured build times and disk |
| | [lift.md](lift.md) | `lift`: anchors, `-k 50 -s 200` for read placement, every option, run times |
| 2. Getting things out | [extract.md](extract.md) | `isa` and `extract`: coordinates, translation through the lift, every option, accuracy and speed |
| | [variant-calls.md](variant-calls.md) | SNP/indel gVCFs with `asmqc-fa --gvcf` and `asmqc-idx`, the SNP-run screen, options, accuracy against AnchorWave, cost |
| | [asmqc-guide.md](asmqc-guide.md) | assembly QC user guide: what it reports, quick start, reading the output, the gVCF format, review workflow, FAQ |
| | [asmqc.md](asmqc.md) | assembly QC technical reference: method, every column, `asmqc` options, agreement with AnchorWave, experimental switches |
| 3. Read alignment | [refmap.md](refmap.md) | `refmap`: walk-through on the toy pangenome in [examples/](examples/), statuses, output table, PS4G/npy, paired-end, the GRITS option set and what it is worth, speed, accuracy, every option, deprecated modes |
| | [grits-overview.md](grits-overview.md) | plain-language summary of the options added for GRITS |
| | [refmap-speed.md](refmap-speed.md) | refmap speed: hit order, what is on by default, `--no-tsv`, measurements, denser suffix array |
| | [chain.md](chain.md) | `chain` for RNA-seq: colinear chaining, PAV breakpoint anchoring, ternary block, paired-end, every option |
| 4. Original commands | [original-commands.md](original-commands.md) | options of `mem`, `sw`, `hapdiv`, `suffix`, `kount`, `get`, `fa2kmer`; paired-end `mem` and `sw` |
| | [extract/DETAILS.md](extract/DETAILS.md) | `extract` and `isa` technical details |
| | [lift-second-ssa.md](lift-second-ssa.md) | how the lift is built and queried |

Scripts with their own documentation: [../scripts/genic-prescreen/README.md](../scripts/genic-prescreen/README.md)
(SNP-run screen; [VALIDATION.md](../scripts/genic-prescreen/VALIDATION.md)), and the Claude Code skill
[../.claude/skills/ropebwt3-phg/SKILL.md](../.claude/skills/ropebwt3-phg/SKILL.md) (index build, check and extension
scripts).

## Design notes and history (background only)

The pages in this section and the next are **working notes and history**, not user documentation. They record how a
feature was planned, built, tested and measured, in the code's own terms, and are kept as written at the time for
background. Each carries a banner saying so. Option names, defaults and outputs may have changed since: where they
disagree with the pages above or with `ropebwt3 <command>`, the pages above and the usage text are current.

| Page | Topic |
|---|---|
| [paired-end/PLAN.md](paired-end/PLAN.md) | `--paired` for refmap, chain, mem and sw: design and measurements |
| [err-profile/PLAN.md](err-profile/PLAN.md) | refmap error-profile filter and reference-span cap |
| [edit-match-frac/PLAN.md](edit-match-frac/PLAN.md) | refmap edit mode (no free read ends), `--min-match-frac`, extended CIGAR |
| [ed-stats/PLAN.md](ed-stats/PLAN.md) | `--ed-stats` / `--ed-hist`: per-read edit distance to every assembly |
| [refmap-speed/README.md](refmap-speed/README.md) | the original refmap speed branch (now integrated, see refmap-speed.md) |
| [sample-relative-thresholds.md](sample-relative-thresholds.md) | caps that scale with the number of assemblies |

## History of `refmap` (first version, background only)

| Page | Topic |
|---|---|
| [plan.md](plan.md) | the original design |
| [handoff.md](handoff.md) | code map and open questions at the first hand-off |
| [experiments.md](experiments.md), [results.md](results.md) | synthetic-locus tests and results |
| [benchmark-maize.md](benchmark-maize.md), [results-maize.md](results-maize.md) | 4-genome maize benchmark: the `--lift` projection against the old walk |
