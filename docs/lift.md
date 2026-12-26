# The lift file: `lift`

`ropebwt3 lift` builds the map from every assembly in an index to one **reference** assembly. `refmap` uses it to
give a reference position to a read found only in other assemblies; `chain --lift`, `asmqc` and `extract --lift`
use it too.

## What it does

It slides along the reference genome and takes a k-mer every `-s` bases. A k-mer that occurs exactly once in the
reference and at most once per assembly is an **anchor**: its position in each assembly is paired with its
position in the reference. The lift file is the list of those pairs, sorted by assembly position. Repeats never
become anchors, and sequence that an assembly has but the reference lacks has no anchors (a read there is
translated from the anchors on either side).

The construction, file format and the query side are described in [lift-second-ssa.md](lift-second-ssa.md).

## Inputs and outputs

```sh
ropebwt3 lift --ref-prefix=B73 -k 50 -s 200 -t 16 -o pan.k50_s200.lift pan.fmd B73_renamed.fa
```

- **Inputs:** the index `pan.fmd` with `pan.fmd.ssa` and `pan.fmd.len.gz` beside it, and the reference FASTA(s),
  with the same contig names as in the index (the renamed `B73_chr1`... file). It stops with
  `ERROR: lift needs .ssa and .len.gz` or `ERROR: no sequence starts with '<prefix>'` otherwise.
- **Output:** one binary file (`-o`, standard output by default) in **`LIFT\2`** format: 16-byte compact records
  (`uint32_t cpos, rpos; int32_t csid, rsid` — 33% smaller than `LIFT\1`), 8-byte aligned for zero-copy `mmap`
  (`-M`), and storing `k`, `stride`, `ref_prefix`, and a sequence-table checksum in the header. `extract`, `refmap`,
  and `asmqc` read `LIFT\2` metadata automatically (and remain backwards-compatible with legacy `LIFT\1` files).
  The builder uses batched joint copy walking with no 64-assembly cap (previously truncated above 64 taxa).
- **Companion `SSA\2`:** `ropebwt3 ssa` now writes 8-byte aligned `SSA\2` for shared `mmap` (`--v1` writes legacy
  `SSA\1`); all readers accept both.

## Options

| Option | Meaning [default] |
|---|---|
| `--ref-prefix=STR` | reference = sequences whose name starts with STR [required] |
| `-k INT` | anchor k-mer length [100] |
| `-s NUM` | anchor stride on the reference, bp [2000] |
| `-m INT` | keep k-mers occurring at most INT times in the whole index; negative = auto, the number of assemblies (name prefixes before `_`) [auto] |
| `-t INT` | threads [4] |
| `-o FILE` | output [stdout] (accepted, though the usage line does not show it) |

## Which `-k` and `-s` to use

- **For GRITS and other read placement, use `-k 50 -s 200`**, not the defaults. The more precise projection
  options of `refmap` (`--lift-local-win`, `--lift-chain-nb`, `--lift-chain-interp`, the "PLACED fix") rely on
  dense anchors. On simulated maize reads, a `-k 50` lift with those options was reported to cut the share of
  badly misplaced PLACED reads from about 43% to about 26% (reported in the development notes, not re-checked
  for this page). The GRITS accuracy measured with and without those options is in
  [refmap.md](refmap.md#grits).
- The defaults `-k 100 -s 2000` are what the original 4-genome benchmark used
  ([results-maize.md](results-maize.md)).
- `asmqc` from a lift is a quick structural check of the assemblies already in an index: [asmqc.md](asmqc.md).

## Run time and size

Measured on one shared 64-core server, from build logs:

| Index | Threads | Wall time | Peak memory | File size |
|---|---|---|---|---|
| maize, 88 assemblies, `-k 50 -s 200` | 16 | 7 min 46 s | 31 GB | 4.3 GB |
| maize, 88 assemblies, `-k 100 -s 200` | 16 | 10 min 56 s | | 6.0 GB |
| cassava, 112 assemblies, `-k 50 -s 200` | 32 | 1 min 23 s | 10.6 GB | 1.67 GB |

## Common problems

- **Another assembly's name starts with the reference's name** (`B73` and `B73x`): its contigs are counted as
  reference. `refmap` reports `X of Y sequences marked as reference` on stderr; X should be the reference's
  contig count.
- **Lift built for another index.** The lift refers to sequences by their index order; rebuild it whenever
  assemblies are added.
