# Read-free assembly haplotype sharing: `hapshare`

`ropebwt3 hapshare` computes haplotype-sharing clusters across the assemblies inside a pangenome index **without
aligning any reads**. For each reference window, it projects and extracts the corresponding sequence from every
founder via `lift` + `isa` + flank snapping, groups matching haplotypes into integer cluster IDs (`0` = reference
haplotype when present, `-1` = missing / unprojected), and outputs compact groups, a wide TSV matrix, or a NumPy array.

## Quick start

```sh
# Compact cluster groups per 10 kb window
ropebwt3 hapshare -M --ref-prefix=B73 --lift=pan.k50_s200.lift -w 10000 -t 16 \
  pan.fmd chr1:1000000-1100000

# Wide matrix TSV + NumPy int32 array (for clustering / PCA / IBD plotting)
ropebwt3 hapshare -M --ref-prefix=B73 --lift=pan.k50_s200.lift -w 10000 --matrix \
  --npy=chr1_hap.npy -t 16 pan.fmd chr1:1000000-5000000 > chr1_hap.tsv

# Allow up to 2 mismatches when merging equal-length haplotypes
ropebwt3 hapshare -M --ref-prefix=B73 --lift=pan.k50_s200.lift -w 5000 -d 2 --matrix \
  pan.fmd chr1:1000000-2000000
```

## Outputs

- **Default (compact TSV):** `chrom  start  end  n_present  n_hap  clusters`
  where `clusters` is semicolon-separated `cluster_id:sample1,sample2` (e.g. `0:B73,Mo17,Oh43;1:Ki3,CML247`).
- **`--matrix` (wide TSV):** `chrom  start  end  n_present  n_hap  <sample1>  <sample2> ...`
  with integer cluster IDs (`0, 1, 2, ...`, `-1` = unprojected/missing).
- **`--npy=FILE`:** `int32` NumPy matrix of shape `(n_windows, n_samples)`, plus `<npy>.windows.tsv` and
  `<npy>.samples.tsv` sidecars.

## Options

| Option | Meaning [default] |
|---|---|
| `--ref-prefix=STR` | reference assembly prefix [required] |
| `--lift=FILE` | liftover map [required] |
| `--lift-k=INT` | anchor k for legacy `LIFT\1` [100] |
| `--isa=FILE` | entry points [`<idx.fmd>.isa`, else derived from `.ssa`] |
| `--lines=FILE` | sample names, one per line [all incl. reference] |
| `--samples=A,B,C` | comma-separated sample names |
| `-w, --win=NUM` | window size in bp [10000] |
| `-s, --step=NUM` | window step in bp [same as `--win`] |
| `-d, --max-diff=INT` | max mismatches to merge equal-length haplotypes [0 = exact identity] |
| `--matrix` | output wide cluster-ID matrix TSV |
| `--npy=FILE` | write `int32` `.npy` cluster matrix + `.windows.tsv`/`.samples.tsv` |
| `--no-snap` | skip flank snapping on projected boundaries |
| `-o FILE` | output TSV (`-` = stdout) [`-`] |
| `-M` | mmap `.fmd`, `.ssa`, and `.lift` |
| `-t INT` | threads [4] |
