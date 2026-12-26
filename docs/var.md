# On-demand multi-sample variant calling & GWAS streaming: `var`

`ropebwt3 var` calls SNPs and deletions across every selected assembly **straight from a pangenome index** — with no
FASTA files and no intermediate per-sample gVCF merge — and streams standard **VCFv4.2**, **TASSEL HapMap**, or
**numeric GWAS dosage** directly to stdout (or gzip).

![On-demand variant calling and direct streaming to GWAS](diagrams/varcall-to-gwas.svg)

## Quick start

```sh
# 1. Multi-sample VCFv4.2 for a candidate gene region (streams to stdout)
ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift -t 16 \
  pan.fmd chr1:1000000-1050000 > gene.vcf

# 2. Pipe biallelic, MAF-filtered SNPs directly into PLINK2 GWAS
ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift -t 16 \
  --fmt=vcf --snps-only --biallelic-only --diploid-inbred \
  --min-maf=0.05 --max-missing=0.2 \
  pan.fmd chr1:1000000-5000000 | plink2 --vcf /dev/stdin --make-bed --out region

# 3. TASSEL HapMap (ready for TASSEL / GAPIT / rMVP)
ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift -t 16 \
  --fmt=hapmap --include-ref --min-maf=0.05 pan.fmd chr1:1000000-5000000 > region.hmp.txt

# 4. Numeric dosage matrix (0 / 1 or 2 / NA) for R, Python, or GEMMA
ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift -t 16 \
  --fmt=dosage --diploid-inbred --min-maf=0.05 --max-missing=0.2 \
  pan.fmd chr1:1000000-5000000 > region.dosage.tsv
```

Omit the region arguments to automatically tile every reference chromosome in `--window` bp chunks (default 2 Mb),
keeping peak memory small even on 100-line panels.

## Output formats

| `--fmt` | Header / columns | Genotypes | Indels |
|---|---|---|---|
| `vcf` | VCFv4.2 (`AC`, `AN`, `AF`, `NS`, `SVTYPE`, `GT`) | haploid `0`/`1`/`.` (or `0/0`/`1/1`/`./.` with `--diploid-inbred`) | SNPs + deletions (`SVTYPE=DEL`); add `--snps-only` to drop deletions |
| `hapmap` | 11-col TASSEL header (`rs#`, `alleles`, `chrom`, `pos`, ...) | `A`/`C`/`G`/`T`/`N` (or `AA`/`CC`/`GG`/`TT`/`NN` with `--diploid-inbred`) | SNPs only |
| `dosage` | `CHROM POS REF ALT MAF F_MISS <samples...>` | `0`/`1`/`NA` (or `0`/`2`/`NA` with `--diploid-inbred`) | biallelic SNPs only |

## When to use `var` vs `asmqc-idx --gvcf`

- Use **`var`** when you want **multi-sample** SNPs/deletions for a region or panel streamed straight into VCF,
  HapMap, dosage, or GWAS tools.
- Use **`asmqc-idx --gvcf`** ([variant-calls.md](variant-calls.md)) when you need a full **base-by-base per-assembly
  gVCF** (including reference blocks, insertions, replacements, `INV` flags, and `ASM_Start`/`ASM_End` coordinates).

## Options

| Option | Meaning [default] |
|---|---|
| `--ref-prefix=STR` | reference assembly prefix (e.g. `B73`) [required] |
| `--lift=FILE` | liftover map (`LIFT\2` stores `k`; pass `--lift-k` for legacy `LIFT\1`) [required] |
| `--lift-k=INT` | anchor k for legacy `LIFT\1` [100] |
| `--isa=FILE` | entry points [`<idx.fmd>.isa`, else derived from `.ssa`] |
| `--lines=FILE` | sample names to include, one per line [all non-ref] |
| `--samples=A,B,C` | comma-separated sample names to include |
| `--include-ref` | include the reference taxon as an all-ref sample column |
| `-r, --region STR` | reference region `CHR:START-END` (0-based half-open, full or bare name; repeatable) |
| `-f, --bed FILE` | BED file of reference regions |
| `--window=NUM` | tile size when scanning whole genome [2000000] |
| `--fmt=STR` | `vcf` \| `hapmap` \| `dosage` [`vcf`] |
| `--snps-only` | emit SNPs only (always on for `hapmap`/`dosage`) |
| `--biallelic-only` | keep only biallelic sites |
| `--diploid-inbred` | emit `0/0`/`1/1`/`./.`, `0`/`2`/`NA`, or `AA`/`CC`/`GG`/`TT`/`NN` |
| `--min-maf=FLOAT` | minimum minor allele frequency [0.0] |
| `--max-missing=FLOAT` | maximum missingness fraction [1.0] |
| `--no-snap` | skip 64-bp flank snapping on projected boundaries |
| `-o FILE` | output file (`-` = stdout; `.gz` compresses) [`-`] |
| `-z` | gzip-compress output (even to stdout) |
| `-M` | mmap `.fmd`, `.ssa`, and `.lift` |
| `-t INT` | threads [4] |
