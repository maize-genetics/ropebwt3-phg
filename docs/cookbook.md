# PHG-Ropewalk Pangenome Cookbook

End-to-end recipes showing how one compressed `ropebwt3-phg` index replaces FASTAs and static VCFs — letting you
query sequence, SNPs, haplotype sharing, read placements, and RNA-seq PAVs directly on demand.

![PHG-Ropewalk Architecture](diagrams/pangenome-architecture.svg)

---

## 1. Build the index once (then archive your FASTAs)

```sh
# Screen candidate assemblies before indexing (cannot be removed later)
ropebwt3 asmqc-fa -t 16 --chains qc.chains.tsv B73.fa Mo17.fa Oh43.fa Ki3.fa > qc.tsv
python3 scripts/asmqc_summary.py --qc qc.tsv --chains qc.chains.tsv --out-tsv qc.summary.tsv

# Build static BWT, lengths, mmap-able SSA\2, compact LIFT\2 (-k 50 -s 200), and .isa
ropebwt3 build -t 16 -do pan.fmd B73_renamed.fa Mo17_renamed.fa Oh43_renamed.fa Ki3_renamed.fa
cat B73_renamed.fa Mo17_renamed.fa Oh43_renamed.fa Ki3_renamed.fa | seqtk comp | cut -f1,2 | gzip > pan.fmd.len.gz
ropebwt3 ssa -t 16 -s 8 -o pan.fmd.ssa pan.fmd
ropebwt3 lift --ref-prefix=B73 -k 50 -s 200 -t 16 -o pan.k50_s200.lift pan.fmd B73_renamed.fa
ropebwt3 isa pan.fmd
```

`-M` memory-maps `.fmd`, `.ssa` (`SSA\2`), and `.lift` (`LIFT\2`), sharing pages across concurrent jobs.

---

## 2. Extract a gene or locus across ALL founders (no FASTAs)

```sh
# Multi-founder FASTA (reference + every assembly), snapped to exact bases
ropebwt3 extract -M --lift=pan.k50_s200.lift --ref-prefix=B73 \
  --to=ALL --include-ref -t 8 pan.fmd B73_chr1:1000000-1008000 > locus_all.fa

# Or emit 6-column BED coordinates to pipe straight into bedtools
ropebwt3 extract -M --lift=pan.k50_s200.lift --ref-prefix=B73 \
  --to=Mo17,Oh43,Ki3 --project-only --bed pan.fmd B73_chr1:1000000-1008000 > locus.bed
```

See [extract.md](extract.md) for boundary snapping and inversion handling.

---

## 3. Stream SNPs directly into GWAS (no static VCFs)

```sh
# Pipe biallelic, MAF-filtered SNPs directly into PLINK2
ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift -t 16 \
  --fmt=vcf --snps-only --biallelic-only --diploid-inbred \
  --min-maf=0.05 --max-missing=0.2 \
  pan.fmd chr1:1000000-5000000 | plink2 --vcf /dev/stdin --make-bed --out gwas_chr1

# Or stream TASSEL HapMap / numeric dosage (0/2/NA)
ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift -t 16 \
  --fmt=hapmap --include-ref --min-maf=0.05 pan.fmd chr1:1000000-5000000 > gwas_chr1.hmp.txt

ropebwt3 var -M --ref-prefix=B73 --lift=pan.k50_s200.lift -t 16 \
  --fmt=dosage --diploid-inbred --min-maf=0.05 pan.fmd chr1:1000000-5000000 > gwas_chr1.dosage.tsv
```

For full per-assembly gVCFs (including reference blocks, insertions, and `INV` flags), run
`ropebwt3 asmqc-idx --ref-prefix=B73 --gvcf gvcf/ pan.fmd`. See [var.md](var.md) and [variant-calls.md](variant-calls.md).

---

## 4. Map assembly haplotype sharing across founders (read-free)

```sh
# Compact cluster IDs + wide matrix TSV + NumPy int32 array
ropebwt3 hapshare -M --ref-prefix=B73 --lift=pan.k50_s200.lift -w 10000 -d 0 \
  --matrix --npy=chr1_hap.npy -t 16 pan.fmd chr1:1000000-5000000 > chr1_hap.tsv
```

See [hapshare.md](hapshare.md).

---

## 5. Low-coverage DNA read placement & GRITS founder imputation

```sh
# --preset=grits applies the full validated GRITS bundle; later flags override
ropebwt3 refmap -M --ref-prefix=B73 --lift=pan.k50_s200.lift --preset=grits -t 16 \
  --ps4g=sample.ps4g --npy=sample.npy --no-tsv pan.fmd reads.fq.gz 2> sample.log

# Or emit standard PAF / headered TSV for general genomics pipelines
ropebwt3 refmap -M --ref-prefix=B73 --lift=pan.k50_s200.lift --paf -t 16 pan.fmd reads.fq.gz > sample.paf
ropebwt3 refmap -M --ref-prefix=B73 --lift=pan.k50_s200.lift --header -t 16 pan.fmd reads.fq.gz > sample.tsv
```

See [refmap.md](refmap.md).

---

## 6. RNA-seq spliced chaining & PAV breakpoint anchoring

```sh
ropebwt3 chain -M --ref-prefix=B73 --lift=pan.k50_s200.lift --header \
  --ps4g=rna.ps4g --npy=rna.npy --anchor-dist-npy -t 16 pan.fmd rnaseq.fq.gz > rna.tsv
```

See [chain.md](chain.md).
