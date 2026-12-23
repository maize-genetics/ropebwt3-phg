# refmap speed changes (branch `refmap-speed`)

> **Design note / history:** kept for background; it may be out of date. The current documentation is [docs/refmap-speed.md](../refmap-speed.md) (all pages: [docs/README.md](../README.md)).

> **Integrated in branch `refmap-speed-integration`** (see [../refmap-speed.md](../refmap-speed.md)): sorted hits are the
> default there too; `--original-hit-order` (joint walk + an exact replay of the original order) replaces
> `RB3_SSA_WALK=old` and reproduces `develop` byte for byte. The text below describes the `refmap-speed` branch as it was.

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

## Hit order, and two integration checks that fail on this branch

`make test`: the C unit tests and the Python tests pass; `test/run_integration.sh` gives 382 passed, 2 failed.
With `RB3_SSA_WALK=old` all 384 pass, and with `RB3_SSA_WALK=oldsort` the same two fail, so both failures come
from the order of the hits, not from joint copy walking. The tests are left as they are.

1. `baseline: ins_query PLACED, 6 carriers`: the expected line lists the carriers in the original order
   (Oh43, B97, CML247, Mo17, Ki3, Tx303). Here they come out as Mo17, CML247, Ki3, Oh43, Tx303, B97: the same
   six carriers and the same position.
2. `--paired: insert size estimate (mean 399.5)`: pair P6 has an exact mate with two reference copies. With
   sorted hits that mate starts at the copy next to its partner, so the pair is CONC rather than MOVED/RESC
   and enters the estimate (42 pairs, mean 400.7; expected 41 pairs, mean 399.5). Final positions are the same.

Why the order matters. refmap breaks ties by hit order: the first hit on each assembly sequence, the majority
reference sequence among the projections, the first of several reference copies. In the original walk the order
falls out of where the sampled suffix-array rows lie, so it changes when the index is sampled differently
(`ssa -s`) and carries no meaning. Here it is fixed: hits are sorted by sequence index (the order of the
sequences in the index), then position.

A fixed order is also one that can be chosen. Ties go to whichever assembly comes first, which is harmless when
the assemblies are equally good but not when their quality is unequal. If the better assemblies should win
ties, the sort key in `ssa_pos_sort` (`ssa.c`) is the one place to change, for example to a rank of the
assemblies by quality given at run time. That is not implemented: for now the order is simply that of the index.
