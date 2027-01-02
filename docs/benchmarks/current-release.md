# Benchmark report (2027-01-01, v0.7.0)

[← Documentation index](../README.md)

This report compares the last **Warptile** build before v0.7.0 with `bcftools` and `PLINK 2` on public 1000 Genomes
Project 30× GRCh38 `chr22` genotypes (`N = 3,202` samples, `1,066,557` variant records). All runs used 16
threads on local storage. Each value is the median of three runs; the tools of one table ran in turn on the same node,
with nothing else running there.

A repeat with v0.7.0 itself on 2027-01-02 gave the same output in every task, and times within 7% of these.

**Main results**

- **Storage**: a `locus-bcf` store takes **100.3 MiB**, 3.2× less than `.bcf` (323.1 MiB) and 2.1× less than PLINK 2
  `vzs` (205.6 MiB). Most of this is `INFO` text, which the other files keep and a bulk import drops: without `INFO`, the
  store is 1.7× smaller than `.bcf` and 1.3× smaller than `vzs`.
- **Import**: 11.1 s, 7.1× faster than `bcftools view -Ob` + `index` and 1.2× faster than `plink2`.
- **Statistics**: `warptile stats` takes 0.60 s, 6.5× faster than `bcftools stats` and slower than `plink2 --freq`
  (**0.42 s**).
- **PCA**: 5.6 s with LD pruning (`plink2` 7.1 s) and 3.3 s without (`plink2` 19.5 s, with less memory).
- **GWAS**: 0.75 s for one trait (`plink2` 0.95 s), about equal for 50 traits. Logistic tests are 4 to 6× faster.
- **Slower than `plink2`**: sample QC (12.0 s and 0.99 s), kinship, and the export of a region as VCF (1.09 s and 0.38 s).

## Setup and dataset provenance

| | |
| --- | --- |
| **Hardware** | Dual-socket Intel Xeon E5-2667 v4 (3.20 GHz), x86-64 Linux compute node, 16 threads, 188 GiB RAM, local `/tmp` storage |
| **Warptile** | Last build before `v0.7.0`, 2027-01-01 (built with `rustc 1.100.1`, `--no-default-features --features mimalloc`, `RAYON_NUM_THREADS=16`) |
| **Comparators** | `bcftools 1.21` (`htslib 1.21`, `--threads 16`), `PLINK v2.0.0-a.7.13` (`--threads 16`) |
| **Dataset** | 1000 Genomes Project 30× GRCh38 phased SNV/indel/SV panel, `chr22` (`N = 3,202` samples, `1,066,557` records: 925,730 SNVs, 137,296 indels, 3,531 SVs; 37,292 multiallelic; Ts/Tv = 2.243) |
| **Public URL** | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` |
| **SHA-256** | `91aeaf0d1e805cf4223c5cbf12e22afc28db1709054c42bd668337219f8fddcc` |
| **Timing / RAM / Disk** | Wall-clock time and peak RSS from `/usr/bin/time -v`; exact byte sizes from `du -sb` |

## 1. Import and disk footprint

| Format / tool | Wall time | Peak RAM | Disk size | Ratio vs `.vcf.gz` |
| --- | ---: | ---: | ---: | ---: |
| Input `.vcf.gz` | – | – | 425.1 MiB | 1.00× |
| **Warptile `locus-bcf`** (`--bulk-load`) | **11.1 s** | 1.21 GiB | **100.3 MiB** | **0.24×** |
| **Warptile `biobank-dual`** (`--bulk-load`) | 1m47.6s | 2.95 GiB | 1.08 GiB | 2.60× |
| `bcftools view -Ob` + `index` | 1m18.4s | **19 MiB** | 323.1 MiB | 0.76× |
| `plink2 --make-pgen vzs` (`.pvar.zst`) | 13.1 s | 1.79 GiB | 205.6 MiB | 0.48× |

- `biobank-dual` additionally builds and encrypts per-sample `.warp` capsules for all 3,202 samples
  alongside the cohort tiles (`.wtl`), enabling single-sample export and read-level (`dp`/`ad`/`ab`)
  filtering. `locus-bcf` stores cohort tiles and call details without per-sample capsules. It ran on another node
  of the same type.
- The source has about 1.1 kB of `INFO` per record. All files above except the Warptile stores hold it. Without
  `INFO`, `.bcf` takes 173.8 MiB and `plink2 vzs` 134.1 MiB.
- 300 files of one sample each (`chr22:16000000-30000000`, `--input-list`) take 11.1 s and 3.5 GiB. A `VCF` of 300
  samples and 2 Mb on standard input takes 0.39 s.

## 2. Variant and allele statistics

| Tool | Wall time | Peak RAM |
| --- | ---: | ---: |
| **Warptile `stats --by-contig`** (`locus-bcf`) | 0.60 s | 194 MiB |
| `plink2 --freq` (`pgen vzs` without `INFO`) | **0.42 s** | 132 MiB |
| `bcftools stats` (from `.bcf`) | 3.91 s | **17 MiB** |

The tools do not do the same work: `warptile stats` reads window summaries that were made at import, while `bcftools` and
`plink2` read all genotypes. Part of the time of `bcftools` goes into `INFO`.

## 3. Sample QC

| Tool | Scope | Wall time | Peak RAM |
| --- | --- | ---: | ---: |
| **Warptile `qc --kinship false`** | Call rate, missingness, Ti/Tv, Het/Hom, inbreeding `F`, sex check, `F_ROH` | 12.0 s | **126 MiB** |
| `plink2 --max-alleles 2 --missing --het` | Missingness and inbreeding `F` (biallelic sites only) | **0.99 s** | 136 MiB |
| **Warptile `qc`** (default) | All of the above + pairwise KING-robust kinship (`N = 3,202`) | 16.3 s | 314 MiB |
| `plink2 --snps-only --max-alleles 2 --make-king-table` | Kinship only (biallelic SNVs) | **7.0 s** | 206 MiB |

`warptile qc` computes more per sample than `plink2 --missing --het`, but that does not explain the whole difference.

## 4. PCA (10 PCs, MAF >= 0.01)

`warptile pca` first removes alleles in linkage disequilibrium (`--indep-pairwise 1000kb 1 0.1`), which leaves
9,797 alleles here. `plink2 --pca` uses all alleles it is given. So each tool was run both ways:

| Alleles | Tool | Wall time | Peak RAM |
| --- | --- | ---: | ---: |
| LD-pruned | **Warptile `pca`** (default) | **5.6 s** | 233 MiB |
| LD-pruned | `plink2 --indep-pairwise 1000kb 1 0.1`, then `--pca 10` | 7.1 s | **225 MiB** |
| All | **Warptile `pca --indep-pairwise 1kb 1 1`** | **3.3 s** | 528 MiB |
| All | `plink2 --pca 10` | 19.5 s | **217 MiB** |

`|r|` between the two tools on PC1, PC2 and PC3 is 0.9992, 0.9989 and 0.9958 with pruning, and 1.0000, 0.9999
and 0.9992 without. Without pruning, Warptile uses 202,537 alleles, because it leaves out positions with more
than one allele. Pruning alone (`ld --indep-pairwise`) takes 0.56 s, in `plink2` 1.22 s.

## 5. Single-variant GWAS (synthetic phenotypes, MAF >= 0.01)

Random traits, 3,202 samples, `241,935` alleles. The case-control trait has about 10 % cases.

| Test | **Warptile `gwas`** | `plink2 --glm` |
| --- | ---: | ---: |
| One quantitative trait | **0.75 s** (260 MiB) | 0.95 s (**134 MiB**) |
| 50 quantitative traits | 7.9 s (608 MiB) | 7.8 s (**157 MiB**) |
| `--case-control` | **1.12 s** (276 MiB) | 4.94 s (**134 MiB**) |
| `--case-control --model genotypic` | **1.43 s** (265 MiB) | 7.88 s (**134 MiB**) |

With fewer cases, the genotypic test takes longer, see the [analytics guide](../analytics-guide.md).

**Numerical parity** of the quantitative test: all 241,935 alleles matched 1-to-1 between Warptile and PLINK 2, with
Pearson `r = 1.0000000000` for `BETA` (max `|Δβ| = 5.0 × 10⁻⁷`) and `r = 1.0000000000` for `-log10(P)` (max
`|Δ| = 2.2 × 10⁻⁶`, matching PLINK 2's 6-significant-digit text formatting).

## 6. Region query and export

`chr22:20000000-21000000` contains 29,874 variant records across 3,202 samples.

| Operation / tool | Output | Wall time | Peak RAM |
| --- | --- | ---: | ---: |
| **Warptile `query --mode summary`** | Allele summary TSV (29,874 rows) | **0.03 s** | 45 MiB |
| `bcftools query` (from `.bcf`) | `AC` and `AN` as stored in `INFO` | 0.22 s | **11 MiB** |
| **Warptile `export --format vcf`** | Full 3,202-sample BGZF VCF | 1.09 s | 1.18 GiB |
| `plink2 --export vcf bgz` (`pgen vzs` without `INFO`) | Full 3,202-sample BGZF VCF | **0.38 s** | 107 MiB |
| `bcftools view -r -Oz` (from `.bcf`) | Full 3,202-sample BGZF VCF | 1.89 s | **20 MiB** |
| **Warptile `export --format vcf`**, all of `chr22` | Full 3,202-sample BGZF VCF | **25.1 s** | 2.31 GiB |
| `bcftools view -Oz`, all of `chr22` (from `.bcf`) | Full 3,202-sample BGZF VCF | 65.5 s | **21 MiB** |

## 7. SQL (build with the default features)

| Query on `variants` | Wall time | Peak RAM |
| --- | ---: | ---: |
| `count(*)`, `sum(ac)`, all of `chr22` | 1.22 s | 882 MiB |
| `count(*)`, `sum(ac)`, `sum(an_total)` of 1 Mb | 0.86 s | 820 MiB |
| `SELECT *` of 100 kb | 0.85 s | 820 MiB |

## Reproducible commands

```bash
export RAYON_NUM_THREADS=16
WORK=$(mktemp -d /tmp/warptile-bench-XXXXXX)
trap 'rm -rf "$WORK"' EXIT

# 1. Build Warptile (lean HPC binary)
cargo build --locked --release -p warptile-cli --no-default-features --features mimalloc
WARPTILE=target/release/warptile

# 2. Fetch public 1000 Genomes 30x GRCh38 chr22 panel
BASE_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
VCF="$WORK/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
curl -sSL -o "$VCF" "$BASE_URL/$(basename "$VCF")"
curl -sSL -o "$VCF.tbi" "$BASE_URL/$(basename "$VCF").tbi"

# 3. Import & format conversion
"$WARPTILE" init --store "$WORK/store_locus" --profile locus-bcf --coord-system GRCh38
"$WARPTILE" ingest --store "$WORK/store_locus" --input "$VCF" --bulk-load
"$WARPTILE" init --store "$WORK/store_bio" --profile biobank-dual --coord-system GRCh38
"$WARPTILE" ingest --store "$WORK/store_bio" --input "$VCF" --bulk-load
bcftools view -Ob --threads 16 -o "$WORK/chr22.bcf" "$VCF"
bcftools index --threads 16 "$WORK/chr22.bcf"
plink2 --vcf "$VCF" --vcf-half-call m --make-pgen vzs --threads 16 --out "$WORK/chr22_vzs"

# 4. Stats, QC, PCA, GWAS, and 1-Mb region query/export
"$WARPTILE" stats --store "$WORK/store_locus" --by-contig --format tsv --out "$WORK/wt_stats.tsv"
bcftools stats --threads 16 "$WORK/chr22.bcf" > "$WORK/bcf_stats.txt"
plink2 --pfile "$WORK/chr22_vzs" vzs --freq --threads 16 --out "$WORK/p2_freq"

"$WARPTILE" qc --store "$WORK/store_locus" --kinship false --out "$WORK/wt_qc.tsv"
plink2 --pfile "$WORK/chr22_vzs" vzs --max-alleles 2 --missing --het --threads 16 --out "$WORK/p2_qc"

"$WARPTILE" pca --store "$WORK/store_locus" --components 10 --min-maf 0.01 --out "$WORK/wt_pca.tsv"
P2="plink2 --pfile $WORK/chr22_vzs vzs --set-all-var-ids @:#:\$r:\$a --new-id-max-allele-len 900 truncate --rm-dup force-first --max-alleles 2 --maf 0.01 --threads 16"
$P2 --indep-pairwise 1000kb 1 0.1 --out "$WORK/p2_prune"
$P2 --extract "$WORK/p2_prune.prune.in" --pca 10 --out "$WORK/p2_pca_pruned"
# The same without pruning
"$WARPTILE" pca --store "$WORK/store_locus" --components 10 --min-maf 0.01 --indep-pairwise 1kb 1 1 \
  --out "$WORK/wt_pca_all.tsv"
$P2 --pca 10 --out "$WORK/p2_pca_all"

# Generate deterministic N(0, 1) trait (seed 42) in pheno_wt.tsv / pheno_p2.tsv, then:
"$WARPTILE" gwas --store "$WORK/store_locus" --phenotypes "$WORK/pheno_wt.tsv" \
  --where 'af >= 0.01 and af <= 0.99' --out "$WORK/wt_gwas.tsv"
plink2 --pfile "$WORK/chr22_vzs" vzs --pheno "$WORK/pheno_p2.tsv" \
  --maf 0.01 --glm allow-no-covars omit-ref --threads 16 --out "$WORK/p2_gwas"

"$WARPTILE" query --store "$WORK/store_locus" --contig chr22 --start 19999999 --end 21000000 \
  --mode summary --out "$WORK/wt_q1mb.tsv"
"$WARPTILE" export --store "$WORK/store_locus" --format vcf --regions chr22:20000000-21000000 \
  --no-index --output "$WORK/wt_e1mb.vcf.gz"
bcftools view -r chr22:20000000-21000000 --threads 16 -Oz -o "$WORK/bcf_1mb.vcf.gz" "$VCF"
plink2 --pfile "$WORK/chr22_vzs" vzs --chr 22 --from-bp 20000000 --to-bp 21000000 \
  --export vcf bgz --threads 16 --out "$WORK/p2_1mb"
```
