# RNA-seq reads: colinear chaining and PAV placement with `chain`

![RNA-seq colinear chaining and PAV breakpoint anchoring](diagrams/chain-rnaseq-pav.svg)

Pass `--header` to print column names on stdout, and `-M` to share `.fmd`, `.ssa` (`SSA\2`), and `.lift` (`LIFT\2`)
pages across processes. Auto `--chain-max-occ` now scales up to 1,024 (previously capped at 256).


`refmap` places a read as a whole, which suits DNA. An RNAseq read is different:
splicing and sequencing error both **fragment** it into several exact matches, so
`chain` collects a read's SMEMs, keeps those that are colinear on the reference,
intersects their assembly sets over the winning chain, and emits one row per exon
segment at that segment's own start base.

```sh
# RNAseq reads -> per-read PS4G rows (reference-anchored)
ropebwt3 chain --ref-prefix=B73 -l 31 -t 20 pan.fmd reads.fq > reads.ps4g

# optional: reject non-canonical introns using the reference sequence
ropebwt3 chain --ref-prefix=B73 --ref-fasta B73.fa -l 31 -t 20 pan.fmd reads.fq
```

Output columns: 1) read name, 2) reference contig, 3) reference position, 4) the
assembly set the read is consistent with (comma-separated indices).

## PAV breakpoint anchoring (`--lift`)

`chain` alone is reference-anchored: a read lying entirely in sequence the
reference lacks has no reference-hitting SMEM and is dropped. Given a `lift` map,
those reads are instead placed at the nearest reference **breakpoint**:

```sh
ropebwt3 lift --ref-prefix=B73 -t 20 -o pan.lift pan.fmd B73.fa
ropebwt3 chain --ref-prefix=B73 --lift pan.lift -l 31 -t 20 pan.fmd reads.fq
```

This adds a fifth column naming the row class, when the row is emitted with the
`pav:` schema (see `--insertion-rows` below):

* **`1` = insertion** — absent from the reference. By default the contig is
  prefixed `pav:` and the position is the nearest breakpoint, snapped to
  `--pav-grid` (default 5000). This is **presence/absence evidence only**: the
  coordinate is deliberately coarse, because a breakpoint is not a base-level
  position. `--insertion-rows=ordinary` instead emits it as an ordinary row at
  the exact (unsnapped) median projected position — see below.
* **`0` = diverged** — present in the reference but too divergent to share an exact
  match. The coordinate is colinear and exact, so by default these are emitted as
  **ordinary rows** (no `pav:` prefix, no snapping) and need no special handling
  downstream. `--diverged-rows=ordinary|pav|drop` changes that.

`--ps4g`, `--npy`, `--label-bed`, `--bin-size`, and `--npy-binary` (documented
in [refmap.md](refmap.md#ps4g-and-npy-output)) apply to `chain` too: every row shown on stdout,
`pav:`-prefixed or not, folds into the same PS4G/npy accumulator. The
accumulator itself has no concept of the `pav:` prefix — it always keys on the
row's real reference sequence and (possibly grid-snapped) position, so a `pav:`
row and an ordinary row landing on the same contig/bin/gameteSet are
indistinguishable once aggregated. `--insertion-rows=ordinary` avoids the
ambiguity by construction, since it never emits a coarse, prefix-only row.

## Ternary read-sharing block (`--anchor-dist-npy`)

`chain` writes the same per-founder ternary + distance block as `refmap` (see
[refmap.md](refmap.md#ps4g-and-npy-output)), with the same options, defaults and validation
(`--anchor-dist-npy` needs `--npy` and `--lift`), the same
`(3*n_gametes+2)`-column int32 layout and the same `.bins.tsv`/`.gametes.tsv`/
`.layout.tsv` sidecars, so downstream readers consume it unchanged:

```sh
ropebwt3 chain --ref-prefix=B73 --lift pan.lift --lift-local-win=20000 -t 20 \
  --insertion-rows=ordinary --ps4g=reads.ps4g \
  --npy=reads.npy --anchor-dist-npy --anchor-dist-thresh=2000 \
  pan.fmd reads.fq > reads.tsv
```

Both commands share one code path: every row printed on stdout is folded into
the PS4G/npy accumulator as (reference contig, row start, founder set), and the
ternary/distance columns are derived per npy row (contig, bin, founder set)
exactly as for `refmap`. For a chained read this means:

* **match (1)** — the founder is in the read's founder set, i.e. it carries
  *every* SMEM of the winning colinear chain (the chain-wide intersection, the
  same set printed in column 4 and counted in the PS4G file). As in `refmap`,
  match is exactly "count > 0" in that row.
* **diverged (0) / deletion (-1)** — any other founder, split by the distance
  from the row's bin start to that founder's nearest `lift` anchor:
  `<= --anchor-dist-thresh` is diverged, farther (or no anchor on that
  contig) is a deletion. The reference gamete is never a deletion.
* **Spliced reads.** A read split by an intron gives one row per exon segment
  at that segment's own start (as on stdout), each carrying the whole read's
  founder set; diverged/deletion is judged at each segment's own position, so a
  founder can be diverged at one exon and deleted at another. A founder that
  lacks any one exon does not support the read, the same whole-read standard
  `refmap` uses.
* **PAV rows** (with `--lift`, reads with no reference SMEM) use the assembly-only
  founder set and the projected position. Grid-snapped insertion rows (the
  default `--insertion-rows=pav`) are looked up at the snapped coordinate, up to
  `--pav-grid` bp from the breakpoint, and `chain` warns about it; pass
  `--insertion-rows=ordinary` to keep them at the exact projected position.

`--lift-local-win`/`--lift-local-tol` apply to `chain`'s lift projections as
they do to `refmap`'s.

## <a name="chain-paired"></a>Paired-end `chain` (`--paired`)

`chain --paired` takes the same inputs as `refmap --paired` (R1 R2, or one interleaved file).
Each mate is chained as in single-end mode, then the pair is classified:

* **`CONC`.** Both mates have rows on the same contig, on opposite strands (when both are
  reference chains), and the gap between their spans is at most max insert + `--max-intron` +
  `--pe-slack`. `--pe-slack` defaults to 0 here, because chain positions are exact. A
  lift-placed (PAV-path) mate gets 2 kb extra, since its position is a projection. The gap is
  measured between the mates' spans, so a spliced mate's own intron doesn't count. The
  `--max-intron` allowance lets RNAseq mates that straddle an intron still pair.
* **`SOLO`.** Only one mate has rows.
* **`DISC`.** Both mates have rows but no concordant placement. Each mate is emitted as in
  single-end mode.

`CONC` and `SOLO` pairs give **one row and one PS4G/npy event**, named after the fragment
(`/1` and `/2` dropped), at the anchor mate's first segment. Here the anchor mate is the one
placed by a chain on B73 itself rather than through the lift; if both or neither are, it is the
mate with more chained bases. The founder set is the intersection of the
mates' sets, falling back to the anchor's set if they share none. With `--support=best` it is the
intersection of the two mates' best sets. `--dup-count` takes `;x=N` from mate 1's name, so name a
collapsed pair `<frag>;x=N/1` and `<frag>;x=N/2`. Every row gets a trailing pair-class column,
after the `pav:` rows' 5th column. The insert size is estimated from pairs whose mates are both
single-segment reference chains, or set with `--pe-isize`.

```sh
ropebwt3 chain --ref-prefix=B73 --lift=pan.lift --paired --support=best --ps4g=pe.ps4g \
  pan.fmd R1.fq R2.fq > pe.chain.tsv
```

## All options

From `ropebwt3 chain` with no arguments. `Usage: ropebwt3 chain [options] <idx.fmd> <seq.fa> [...]`.

| Option | Meaning [default] |
|---|---|
| `--ref-prefix=STR` | reference = sequences whose name starts with STR [required] |
| `-l INT` | minimum SMEM length [31]. 19 is too short to be specific on a plant pangenome |
| `--max-intron=NUM` | reject a chain link whose unexplained reference jump exceeds this [500] |
| `--gap-intron=INT` | reference gap that starts a new exon segment [30] |
| `--chain-max-occ=INT` | skip SMEMs whose FM interval exceeds this [auto: min(2 x number of samples, 256)] |
| `--ref-fasta=FILE` | reference/pangenome FASTA: GT-AG splice check on intron-gap links |
| `--splice-min=INT` | reference gap above which the GT-AG check applies [10] |
| `--lift=FILE` | `ropebwt3 lift` map; enables PAV breakpoint anchoring (above) |
| `--diverged-rows=STR` | routing of diverged rows: `ordinary`, `pav` or `drop` [ordinary] |
| `--insertion-rows=STR` | routing of true-insertion rows: `ordinary` (inline at the exact median projected position), `pav` (grid-snapped, `pav:`-prefixed) or `drop` [pav] |
| `--pav-grid=NUM` | snap the emitted `pav:` position to this grid; 0 = exact projected position [5000] |
| `--pav-agree=NUM` | maximum spread among the assemblies' projections before the read is suppressed as unplaceable [5000] |
| `--pav-min-len=INT` | minimum longest assembly-only SMEM to emit a `pav:` row [60] |
| `--support=STR` | founder set of a chained read: `chain` = intersection over the chain's SMEMs; `best` = the assemblies covering the most read bases, counting assembly-only SMEMs too (for diverged or out-of-panel alleles, where `chain` wrongly credits the reference) [chain] |
| `--support-tol=INT` | `--support=best`: keep assemblies within INT covered bases of the best [0] |
| `--support-win=NUM` | `--support=best --lift`: an assembly-only SMEM counts only if it projects within NUM bp of the chain's reference span (0 = off) [10000] |
| `--dup-count` | a read named `<name>;x=N` stands for N identical reads and adds N to the PS4G/npy counts |
| `--trim-polya=INT` | trim a terminal poly-A (3') / poly-T (5') run of at least INT bp before searching; measured as a no-op here [0] |
| `--ps4g=FILE` | PS4G v2.0 gamete-support counts, aggregated over all rows |
| `--npy=FILE` | dense (bin x gamete+2) numpy array |
| `--label-bed=FILE` | diploid training labels: `chrom start end sampleA [sampleB]` |
| `--bin-size=NUM` | PS4G/npy bin size in bp [256] |
| `--npy-binary` | npy: presence (1) instead of read counts |
| `--lift-local-win=NUM` | lift projection: nearest collinear flanking anchors within NUM bp first (0 = off) [0] |
| `--lift-local-tol=NUM` | tolerance for `--lift-local-win` [1000] |
| `--anchor-dist-npy`, `--anchor-dist-thresh=NUM` | with `--npy` and `--lift`: the ternary + distance block, as for refmap [off, 2000] |
| `--paired` | mate pairs: `R1 R2`, or one interleaved file (above). Accepted by `chain` but not listed in its usage text |
| `--pe-isize=MEAN,SD`, `--pe-slack=NUM` | `--paired`: fixed insert size [estimated]; slack [0] |
| `-t INT` | threads [4] |
| `-p INT` | positions located per SMEM [64] |
| `-L` | one sequence per line in the input |
| `-K NUM` | query batch size [100m] |
| `-M` | memory-map the FMD |

## Run time and accuracy

Not yet measured on this branch as a stand-alone benchmark. Hits are located the same way as before the refmap
speed-up, and `chain` output is unchanged by it ([refmap-speed.md](refmap-speed.md)).
