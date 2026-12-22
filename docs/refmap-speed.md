# `ropebwt3 refmap` speed: what is on by default, what is opt-in

Branch `refmap-speed-integration` = `develop` + the `refmap-speed` work (buckler4, merged with its history) + the
changes below.

## Output change: hits in (sequence, position) order by default

**refmap's default output differs slightly from `develop`.** A read's located hits are now ordered by (sequence,
position) instead of the order the suffix-array sampling gives. The SET of hits is the same; refmap breaks ties by hit
order (first reference copy of an EXACT read, the copy kept per assembly sequence before lift projection, the order of
the carrier list), so a few placements change:

- 0.02-0.24% of reads change status (almost all FILTERED <-> PLACED, in both directions; no EXACT or MULTI read
  changes), 0.2-1.6% of PS4G rows differ, carrier sets never change (measured on grape amplicon and skim, Tripsacum,
  maize 25-NAM and 88-line inputs; table in the measurements below);
- the output no longer depends on the SA sampling rate (`ssa -s`): byte-identical across `-s 8` and `-s 6`;
- GRITS accuracy: 18 simulated maize samples at 0.1x (3 per class), whole-chromosome decode: class means within
  +-0.023 pp SNP+RefCall and <= 0.002 pp gene-window per event, router call identical in all 18 (noise);
- **read matrices (npy/PS4G) made before and after this change are not byte-identical**: checksums quoted in downstream
  docs must be regenerated;
- `--original-hit-order` gives the old order and reproduces `develop` byte for byte (TSV, npy + sidecars, PS4G) on all
  five test inputs at 1, 8 and 16 threads, still with every speed-up below (joint walk + exact replay of the old order).

What else follows refmap's hit order: `refmap --paired` (mate rescue picks among the hits; the insert-size estimate
can change, e.g. the test fixture's P6 now pairs directly), `--ps4g-per-read`, `--ed-stats` is unaffected (own search).
Unchanged at defaults: `mem`, `sw`, `chain` (they always sorted), `extract`, `asmqc`, `lift`, `build`, `ssa`.

## On by default (output unchanged apart from the hit order above)

| Change | Where | Why it is exact |
|---|---|---|
| Reads processed 32 at a time; whole-read backward search of the 32 in turns with prefetch | `worker_for_refmap_chunk`, `refmap_query_interval_batch` (from `refmap-speed`) | each read gets the same interval |
| Locate: joint copy walking of all copies of a read, 32 reads in turns (from `refmap-speed`); hits sorted | `rb3_ssa_multi_set_batch` (`ssa.c`) | same hit set as `rb3_ssa_multi()` |
| `--original-hit-order`: the joint walk, then an exact **replay** of `rb3_ssa_multi()`'s order | `rb3_ssa_multi_batch_joint` (`ssa.c`) | the original loop runs unchanged (same heap, pops, splits, stop); each rank it asks for is answered from a record of the joint walk, which ranked every row the original visits. Debug check `RB3_LOCATE_CHECK=1` |
| Longest-SMEM fallback (reads without an end-to-end match) without listing shorter SMEMs, 32 reads in turns with prefetch | `rb3_fmd_smem_longest[_batch]` (`fm-index.c`) | same walk with the minimum length raised to best+1; first longest SMEM kept. Debug check `RB3_SMEM_CHECK=1` |
| Identical reads placed once per batch, result copied | `refmap_dedup`, `worker_for_refmap_dup` | a read's result depends on its sequence only. Off with `--ed-stats`/`--ed-hist`, per-assembly walk, `--kmer` |
| Lift: 16-kb bucket index per assembly sequence, quickselect median | `lift.c` (from `refmap-speed`) | same anchors searched, same median |
| npy finalize: rows in parallel, nearest-anchor search continued along sorted rows | `ps4g.c`, `rb3_lift_nearest_ref_hint` | each row filled as before by one thread |
| Lift reference-position index (`--anchor-dist-npy`) built with `-t` threads | `rb3_lift_ridx_build_mt` | each bucket sorted by one `qsort` |
| Index (BWT blocks, SSA) read with `-t` threads by `pread`; `--lift` file read alongside | `rld0.c`, `ssa.c`, `main_search` | same bytes |
| mem/chain `-p`: each SMEM located by joint walking (`rb3_ssa_multi_set`) | `worker_for_seq` | same hits, same (sid, pos) sort as before |

## Opt-in

| Option | Effect on output | Gain |
|---|---|---|
| `--no-tsv` | no per-read table on stdout; implies `--filter-early`. npy, sidecars and PS4G byte-identical | 6-27% less CPU (GRITS runs only need the npy) |
| `--filter-early` | single-end: reads failing `--min-core-len`/`--err-max-events` are rejected before locating. npy/PS4G identical; their table rows are FILTERED with no hit list (also those that would have been UNPLACED) | same as above, keeps the table |
| `--original-hit-order` | the hit order of `develop` (SA-sampling dependent): byte-identical to `develop` | 4-13% more CPU than the default |
| `--sorted-hits` | the default (accepted so that older command lines run) | - |
| `--timing` | none (time per stage on stderr) | - |

Debug environment switches (not options): `RB3_NO_BATCH=1` (read by read), `RB3_LOCATE_REPLAY=0` (original walk in
turns instead of joint walk + replay), `RB3_NO_DEDUP=1`, `RB3_LOCATE_CHECK=1`, `RB3_SMEM_CHECK=1` (compare with the
original algorithms, abort on a difference; with `--original-hit-order`). `RB3_SSA_WALK` of the `refmap-speed` branch
is gone (sorted = default, `--original-hit-order`).

## Measurements

Measured 22 Dec 2026 on a shared server (2 x 32-core AMD EPYC 9355, 2 NUMA nodes), index files in page cache, plain FASTQ/FASTA
input, standard GRITS refmap options (grape: `-M --bin-size=256 --filter-stats --err-stats` added). The machine was shared
(load average 35-55 on 64 cores), so wall times are +-10%. CPU-s = user + sys at 16 threads, per million reads.

| input (reads) | develop CPU-s/M | default CPU-s/M | `--no-tsv` | `--original-hit-order` | wall t8 dev -> default (s) | t16 | t32 |
|---|---|---|---|---|---|---|---|
| grape amplicon, simulated (252k, 44.7k distinct) | 815 | 83 | 64 | 91 | 26.1 -> 3.3 | 14.9 -> 2.3 | 9.1 -> 1.7 |
| grape skim, real (1 M) | 919 | 301 | 251 | 337 | 120.6 -> 38.6 | 63.0 -> 20.4 | 35.3 -> 11.7 |
| Tripsacum T086, real (500k) | 431 | 189 | 135 | 198 | 30.6 -> 12.6 | 17.7 -> 7.3 | 11.5 -> 4.6 |
| maize 25-NAM, simulated OUT-HYB (1 M) | 674 | 251 | 223 | 270 | 89.0 -> 32.7 | 48.1 -> 17.4 | 27.0 -> 10.2 |
| maize 88-line, same reads (1 M) | 1435 | 436 | 407 | 488 | 165.7 -> 55.9 | 111.0 -> 31.0 | 60.3 -> 18.1 |

(develop runs were measured at load 37-55, the new default at load 22-37; CPU-s are less sensitive to load than wall
times.) Default vs develop output: reads changing status grape amplicon 0.107%, grape skim 0.240%, Tripsacum 0.099%,
maize 25-NAM 0.020%, maize 88 0.056%; PS4G rows only in the develop output 0.23 / 1.62 / 1.34 / 0.65 / 0.64%; npy rows
9,292 -> 9,306, 545,138 -> 545,089, 140,878 -> 140,881, 556,363 -> 556,451, 629,260 -> 629,269; carrier sets unchanged.

Time per stage of the default (thread-seconds, 16 threads; `--timing`): locate (SA walk) is 55-70% of the work
(grape skim 253 of 355 s, maize 25-NAM 147 of 261, maize 88 313 of 459, Tripsacum 52 of 91), lift projection
7-17%, whole-read backward search 9-21%, SMEM fallback + error events 4-18%. Loading, input, output and npy
finalize together are now < 1.5 s per run at 16 threads (maize 88: was ~12 s). Scaling is close to linear to 16
threads (maize 25-NAM step-1 wall 234 s at 1 thread, 16.5 s at 16) and 1.6-1.8x from 16 to 32 on this loaded machine.

## Memory

Peak RSS is unchanged (the index dominates: grape 8.8 GB, maize 25-NAM 10-12 GB, maize 88 29 GB, Tripsacum 13 GB);
the new per-chunk state is a few MB per thread. A denser suffix-array sample trades memory for locate time, see
below.

Denser suffix-array sample, grape 61-haplotype index, 1 M real skim reads, 16 threads (measured; `ssa -s 6` took
62 min with 8 threads, 12.5 GB RAM):

| SSA | file | peak RSS | CPU-s (`--original-hit-order`) | locate thread-s | wall | CPU-s (default) |
|---|---|---|---|---|---|---|
| `-s 8` (1/256, as built) | 1.9 GB | 10.8 GB | 342 | 242 | 23.3 s | 312 |
| `-s 6` (1/64) | 7.5 GB | 16.4 GB | 151 | 50 | 11.3 s | 144 |

A 4x denser sample costs 4x the SSA file (+5.6 GB here; maize 88: 12 -> ~49 GB inferred, the `refmap-speed` README
measured 29 -> 65 GB RSS) and makes locate ~5x and the whole run ~2.2x faster. The default output is byte-identical
for `-s 8` and `-s 6` (grape 1 M reads, measured), so a denser SSA is now a pure speed/memory choice; with
`--original-hit-order` the output depends on the sampling (0.17% of reads differ between -s 8 and -s 6). `-s 7` was
not measured (inferred: about halfway).

## Recommended settings

| Use case | Settings |
|---|---|
| One small sample (amplicon panel, < 1 M reads) | defaults; `-t` = cores you have (index loading is now parallel too); add `--no-tsv` if only the npy is used. Identical reads are collapsed automatically |
| Big batch of samples | one process per sample with `-t 16` scales well (see the thread table); run 2-4 samples side by side rather than one at `-t 64`. Keep the index files in page cache (or on local disk) |
| Amplicon (rhAmpSeq) | defaults: 80% of reads are copies and are placed once |
| Large panel (88 maize lines) | defaults + `--no-tsv` for GRITS; `-M` (mmap) lets processes on one machine share the BWT pages (the SSA is still loaded per process); a denser SSA (`ssa -s 6`) roughly halves CPU if the memory is there |
| gzip input | decompression is single-threaded (zlib, ~1.5 s per million reads); for big files pass `<(pigz -dc reads.fq.gz)` |
