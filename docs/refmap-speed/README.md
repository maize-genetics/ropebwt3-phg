# refmap speed changes (branch `refmap-speed`)

Placement with `ropebwt3 refmap` is about 3 times faster on this branch with the same index files and the
same memory (29 GB for maizegdb88, 88 assemblies), and 3 to 4 times with the new `--filter-early` option.

## Where the time went

![CPU time by step, before and after](time-shares.svg)

## Joint copy walking

A read's match has one copy in each haplotype that carries it. The index stores a genome position for only
one base in 256, so to locate a copy the program walks left along that genome until it meets a stored
position. The original code walked each copy separately. Here the copies walk together and part only where
the genomes differ (`rb3_ssa_multi_set`, `rb3_ssa_multi_set_batch` in `ssa.c`), and the walks of 32 reads take
turns so that memory fetches overlap.

![Copies walking alone, and together](joint-copy-walking.svg)

Hits are then sorted by (sequence, position). This is the one change in output: in the original code the
order of hits depends on the suffix-array sampling and refmap breaks ties by that order. `RB3_SSA_WALK=old`
restores the original walk and order; `RB3_SSA_WALK=oldsort` the original walk with sorted hits.

## Speed against memory

![CPU time and memory for three settings](speed-vs-memory.svg)

A denser suffix-array sample (`ropebwt3 ssa -s 6`) gives a further 1.6 times but takes memory from 29 to
65 GB. It is not needed for the gains above.

## Options and switches added

| | |
|---|---|
| `--filter-early` | apply `--min-core-len` and `--err-max-events` before locating (single-end). npy and PS4G unchanged; text rows of rejected reads lose their hit list. Off by default. |
| `RB3_SSA_WALK=old\|oldsort` | environment switch for comparison, see above |
| `RB3_NO_BATCH=1` | locate read by read instead of 32 at a time (same output) |
