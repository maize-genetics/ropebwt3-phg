# Assembly QC before indexing: `asmqc-fa` and `asmqc`

The full user guide is the repository's `docs/asmqc-guide.md` (worked examples, every flag, review workflow,
FAQ); the method and all columns are in `docs/asmqc.md`. Read those when you need more than this summary.

## Why

An assembly cannot be removed from an index. A truncated chromosome, two chromosomes swapped or joined, or a
chromosome left in scaffolds will put wrong coordinates into everything built on the index. `asmqc-fa`
catches these in minutes per assembly, so screen every candidate **before** `build_index.sh` /
`add_assembly.sh`, and screen candidates **together in one batch** (shared inversions are recognised only
within a batch).

## Two commands

| | `asmqc-fa` | `asmqc` |
|---|---|---|
| Input | reference FASTA + assembly FASTAs; no index needed | an existing index's lift + `.fmd.len.gz` |
| Gives | structure (mapped, inverted, other chromosome, scaffolds) **and** SNPs / indels | structure only, no SNPs |
| Use for | screening candidates before they go in | re-checking assemblies already in an index, in seconds |
| Cost (maize, measured) | a few minutes and ~8 GB per assembly | seconds |

```sh
# screen a batch against the reference (the reference's anchors are built once for the batch)
ropebwt3 asmqc-fa -t 16 --chains batch.chains.tsv B73.fa lineA.fa lineB.fa lineC.fa > batch.qc.tsv
# one row per line with check / note flags (script in the repository's scripts/ directory; standard-library Python)
python3 scripts/asmqc_summary.py --qc batch.qc.tsv --chains batch.chains.tsv \
    --out-tsv batch.summary.tsv --out-json batch.summary.json

# lines already in an index: pass the -k and -s the lift was built with (not stored in the file)
ropebwt3 asmqc --ref-prefix=B73 -k 50 -s 200 -t 16 maize25.k50_s200.lift maize25.fmd.len.gz > indexed.qc.tsv
```

Optional: `--variants FILE` (asmqc-fa) writes every SNP / INS / DEL / REP with its 1-based reference position
(large: ~0.5 GB per maize line). Memory stays at about one reference plus one assembly whatever the batch size,
because assemblies are processed one after another.

**Names.** `asmqc-fa` names each line after its file (text before the first `.`; a `_renamed` suffix is
dropped), and the reference too (`--ref-name` overrides); `_` in either becomes `-`, since `_` separates taxon and chromosome. Chromosomes are matched to the reference by number:
`chr1`, `chr01`, `Chr1`, `lineA_chr1` and bare `1` all work. Sequences that are not recognised as chromosomes
are treated as unplaced scaffolds, so an assembly whose chromosomes have unusual names will look like "all
scaffolds": rename them first.

## Reading the output

`batch.qc.tsv` has one row per line and reference chromosome plus an `ALL` row. Look at these first:

| Column | Meaning | What is normal |
|---|---|---|
| `frac_mapped` | fraction of the reference chromosome found, in order, on the matching assembly chromosome | maize inbreds vs B73: mostly 98-100%. Below 95% is worth a look; below 90% usually means something structural |
| `other_chr_bp` | reference bp found on a **different** assembly chromosome | near 0; Mb here = misjoin, swap or translocation |
| `scaf_bp` | reference bp found on unplaced scaffolds | Mb here = chromosome not fully assembled or placed |
| `inv_bp` | reference bp found inverted on the matching chromosome | real inversions exist; one shared by several lines at the same breakpoints is most likely real |
| `numSNPs`, `numIndels`, `numBasesInserted`, `numBasesDeleted`, `percentRefAligned` | sequence differences (`asmqc-fa` only) | use to rank lines by divergence |

`batch.chains.tsv` says where each piece of the reference went (`ref_seq ref_start ref_end asm_seq asm_start
asm_end strand n_anchor class`, class `syn`, `syn_inv`, `other_chr` or `scaffold`): use it to explain a flag.

`batch.summary.tsv` gives each line a status **check**, **note** or **clean** with plain-language flags.
Default thresholds (options of `asmqc_summary.py`: `--check-mapped`, `--note-mapped`, `--check-mb`,
`--note-mb`, `--genome-mapped`): check when a chromosome is < 90% mapped or has >= 10 Mb inverted, on other
chromosomes or on scaffolds, or the genome is < 97% mapped; note at 90-95% mapped or 5-10 Mb; shared
inversions and unusually high divergence are notes. The flag text always says "of B73", whatever the reference.

### Patterns to look for

- **Low mapped fraction on one chromosome** with Mb in `other_chr_bp`: part of it sits on another chromosome.
  The chains file shows which. If two chromosomes each carry the other's sequence (`other_chr` chains in both
  directions covering most of each, `frac_mapped` near 0 for both), the chromosome labels are **swapped** in
  the assembly. In an index, anything that uses that line's own chromosome names (e.g. `extract Line_chr1:...`,
  per-chromosome comparisons) is then wrong. Fix the FASTA (swap the two names) and re-screen.
- **Mb in `scaf_bp`**: chromosome incomplete; the missing part is on scaffolds.
- **Large `inv_bp`**: check whether other lines share the breakpoints (summary says so); unshared large
  inversions deserve a look at the assembly's own evidence.
- **Low mapped fraction everywhere**: wrong reference, wrong species, or chromosome names not recognised.
- In maize, part of chr6 near the rDNA array maps at ~93-95% in every line; such repeated notes can usually be
  ignored.

## Limits (from the guide)

- The QC table is a screen, not an alignment. For SNP and indel calls as a gVCF, see `references/variant-calls.md`
  (`asmqc-fa --gvcf`, `asmqc-idx`); for a full alignment (MAF), or calls validated against a whole-genome aligner,
  use AnchorWave.
- Mapped, identical, inserted and deleted bp agree with AnchorWave within a few percent (24 NAM founders);
  indel event counts are ~0.77x AnchorWave's, and **SNP counts are lower** at a near-constant ratio (sequence
  AnchorWave aligns to a nearby repeat copy is counted here as deleted + inserted). Lines rank the same.
- Compare with AnchorWave only on the same assembly files.
- Anchors are single-copy k-mers; repeat-only regions give no anchors and count as gaps.
- `asmqc` (lift mode) gives no SNP-level numbers, and only covers assemblies already in an index.

## After the screen

Review **check** lines first, then **note** lines; build the index (`building.md`) from the lines that pass,
and keep `batch.qc.tsv`, the chains file and the summary with the index as its QC record.
