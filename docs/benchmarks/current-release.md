# Benchmark report (v0.6.2)

[← Documentation index](../README.md)

This report measures **Warptile v0.6.2** head-to-head against `bcftools` and `PLINK 2` on public
1000 Genomes Project 30× GRCh38 `chr22` genotypes (`N = 3,202` samples, `1,066,557` variant
records). All runs used 16 threads on local `/tmp` storage.

Values marked † are from a second run, made to compare the tools on equal terms: same CPU model, a Warptile
build shortly after v0.6.2, median of three runs. Do not compare them with the values of the first run, which were
measured on another day.

**Main results**

- **Compact cohort storage**: `warptile` (`locus-bcf`) stores the full 3,202-sample `chr22` cohort
  in **137.4 MiB** — **3.1× smaller** than the input `.vcf.gz` (425.1 MiB), **2.4× smaller** than
  indexed `.bcf` (330.7 MiB), **1.5× smaller** than Zstd-compressed PLINK 2 `vzs` (205.6 MiB), and
  **9.0× smaller** than default PLINK 2 `.pgen+.pvar+.psam` (1.21 GiB). Most of this is `INFO` text, which
  the other files keep and a bulk import drops: without `INFO`, Warptile is **1.3× smaller** than `.bcf`
  and about as large as PLINK 2 `vzs`.
- **Fast cohort import and stats**: `locus-bcf --bulk-load` imports in **17.2 s** (**3.9× faster**
  than `bcftools view -Ob` + `index` at 68.2 s). `warptile stats` finishes in **0.54 s** (**4.1×
  faster** than `bcftools stats` on `.bcf`, **11.8× faster** on `.vcf.gz`, and **1.5× faster** than
  `plink2 --freq`), because it reads summaries made at import instead of all genotypes.
- **PCA** †: with the same LD pruning, `warptile pca` and `plink2` are about equally fast (5.7 s and 6.5 s).
  Without pruning, Warptile is **4.6× faster** (4.7 s and 21.3 s) but needs 2.3× the memory.
- **Region queries and export** †: summarizing a 1-Mb locus (`chr22:20000000-21000000`, 29,874
  variants) takes **0.03 s**. Exporting it as VCF takes 1.12 s: faster than `bcftools` from `.bcf`
  (1.91 s), slower than `plink2` (**0.38 s**), and with far more memory than both.
- **GWAS parity and caveats**: single-variant quantitative GWAS (`MAF >= 0.01`, 241,935 alleles)
  matches `plink2 --glm` with `r = 1.0000000000` for both `BETA` and `-log10(P)` across all
  241,935 alleles, while `plink2 --glm` (0.86 s) is faster than `warptile gwas` (2.85 s) and
  `plink2 --missing --het` (0.97 s) is faster than `warptile qc` because `warptile qc` also
  computes Ti/Tv, Het/Hom, sex checks, ROH (`F_ROH`), and optional pairwise KING kinship.

## Setup and dataset provenance

| | |
| --- | --- |
| **Hardware** | Dual-socket Intel Xeon E5-2667 v4 (3.20 GHz), x86-64 Linux compute node, 16 threads, 188 GiB RAM, local `/tmp` storage |
| **Warptile** | `v0.6.2` (built with `rustc 1.100.1`, `--no-default-features --features mimalloc`, `RAYON_NUM_THREADS=16`) |
| **Comparators** | `bcftools 1.21` (`htslib 1.21`, `--threads 16`), `PLINK v2.0.0-a.7.13` (`--threads 16`) |
| **Dataset** | 1000 Genomes Project 30× GRCh38 phased SNV/indel/SV panel, `chr22` (`N = 3,202` samples, `1,066,557` records: 925,730 SNVs, 137,296 indels, 3,531 SVs; 37,292 multiallelic; Ts/Tv = 2.243) |
| **Public URL** | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` |
| **SHA-256** | `91aeaf0d1e805cf4223c5cbf12e22afc28db1709054c42bd668337219f8fddcc` |
| **Timing / RAM / Disk** | Wall-clock time and peak RSS from `/usr/bin/time -v`; exact byte sizes from `du -sb` |

## 1. Import and disk footprint

| Format / tool | Wall time | Peak RAM | Disk size | Ratio vs `.vcf.gz` |
| --- | ---: | ---: | ---: | ---: |
| Input `.vcf.gz` (+ `.tbi`) | – | – | 425.1 MiB | 1.00× |
| **Warptile `locus-bcf`** (`--bulk-load`) | **17.19 s** | 1.23 GiB | **137.4 MiB** | **0.32×** |
| **Warptile `biobank-dual`** (`--bulk-load`) | 2m34.4s | 5.27 GiB | 1.12 GiB | 2.70× |
| `bcftools view -Ob` + `index` | 1m08.2s | **15.2 MiB** | 330.7 MiB | 0.78× |
| `plink2 --make-pgen vzs` (`.pvar.zst`) | 13.29 s | 1.79 GiB | 205.6 MiB | 0.48× |
| `plink2 --make-pgen` (uncompressed `.pvar`) | **11.46 s** | 1.64 GiB | 1.21 GiB | 2.92× |

- `biobank-dual` additionally builds and encrypts per-sample `.warp` capsules for all 3,202 samples
  alongside the cohort tiles (`.wtl`), enabling single-sample export and read-level (`dp`/`ad`/`ab`)
  filtering. `locus-bcf` stores cohort tiles and call details without per-sample capsules.
- `bcftools` time is the sum of `bcftools view -Ob` (66.90 s) and `bcftools index` (1.25 s).
- The source has about 1.1 kB of `INFO` per record. All files above except the Warptile stores hold it. Sizes
  after `bcftools annotate -x INFO` †: `.bcf` 173.9 MiB (1.27× the `locus-bcf` store), `plink2 vzs` 134.1 MiB
  (0.98×).
- Default `plink2 --make-pgen` writes an uncompressed 1.09 GiB `.pvar` alongside the 126.4 MiB
  `.pgen`; passing `vzs` compresses `.pvar.zst` to 79.2 MiB (205.6 MiB total).

## 2. Variant and allele statistics

| Tool | Wall time | Peak RAM | Speedup vs comparator |
| --- | ---: | ---: | ---: |
| **Warptile `stats --by-contig`** (`locus-bcf`) | **0.54 s** | 193 MiB | – |
| **Warptile `stats --by-contig`** (`biobank-dual`) | **0.54 s** | 194 MiB | – |
| `plink2 --freq` | 0.79 s | 170 MiB | **1.5×** faster |
| `bcftools stats` (from `.bcf`) | 2.24 s | **13.0 MiB** | **4.1×** faster |
| `bcftools stats` (from `.vcf.gz`) | 6.36 s | 12.8 MiB | **11.8×** faster |

The tools do not do the same work: `warptile stats` reads window summaries that were made at import, so the
time is the same for both profiles, while `bcftools` and `plink2` read all genotypes. Part of the time of
`bcftools` goes into `INFO`: without it, `bcftools stats` takes 2.63 s instead of 3.94 s †.

## 3. Sample QC

| Tool | Scope | Wall time | Peak RAM |
| --- | --- | ---: | ---: |
| **Warptile `qc --kinship false`** | Call rate, missingness, Ti/Tv, Het/Hom, inbreeding `F`, sex check, `F_ROH` | 36.76 s | **83.1 MiB** |
| **Warptile `qc`** (default) | All of the above + pairwise KING-robust kinship (`N = 3,202`) | 6m32.9s | 121 MiB |
| `plink2 --max-alleles 2 --missing --het` | Missingness and inbreeding `F` (biallelic sites only) | **0.97 s** | 211 MiB |

`plink2 --missing --het` is faster because it computes only missingness and heterozygosity on
biallelic sites. `warptile qc` runs a broader per-sample QC battery (including ROH segmentation and,
by default for cohorts `<= 4,096`, pairwise KING-robust kinship) in under 125 MiB of RAM.

## 4. PCA (10 PCs, MAF >= 0.01) †

`warptile pca` first removes alleles in linkage disequilibrium (`--indep-pairwise 1000kb 1 0.1`), which leaves
9,797 alleles here. `plink2 --pca` uses all alleles it is given. So each tool was run both ways:

| Alleles | Tool | Wall time | Peak RAM |
| --- | --- | ---: | ---: |
| LD-pruned | **Warptile `pca`** (default) | **5.74 s** | **209 MiB** |
| LD-pruned | `plink2 --indep-pairwise 1000kb 1 0.1`, then `--pca 10` | 4.05 s + 2.48 s | 231 MiB |
| All | **Warptile `pca --indep-pairwise 1kb 1 1`** | **4.67 s** | 508 MiB |
| All | `plink2 --pca 10` | 21.3 s | **224 MiB** |

`|r|` between the two tools on PC1, PC2 and PC3 is 0.9992, 0.9989 and 0.9958 with pruning, and 1.0000, 0.9999
and 0.9992 without. Without pruning, Warptile uses 202,537 alleles, because it leaves out positions with more
than one allele. Earlier versions of this page compared the pruned PCA of Warptile with `plink2 --pca approx` on
all alleles, which is meant for more than 5,000 samples and slower than `--pca` here.

## 5. Single-variant GWAS (synthetic quantitative phenotype, MAF >= 0.01)

A deterministic standard-normal trait (`Y ~ N(0, 1)`, Python `random.Random(42)`) was tested across
all 3,202 samples on alleles with `MAF >= 0.01` (`241,935` alleles).

| Tool | Wall time | Peak RAM | Tested alleles |
| --- | ---: | ---: | ---: |
| **Warptile `gwas`** | 2.85 s | 202 MiB | 241,935 |
| `plink2 --glm allow-no-covars omit-ref` | **0.86 s** | **164 MiB** | 241,935 |

**Numerical parity**: all 241,935 alleles matched 1-to-1 between Warptile and PLINK 2, with Pearson
`r = 1.0000000000` for `BETA` (max `|Δβ| = 5.0 × 10⁻⁷`) and `r = 1.0000000000` for `-log10(P)` (max
`|Δ| = 2.2 × 10⁻⁶`, matching PLINK 2's 6-significant-digit text formatting).

## 6. 1-Mb region query and export (`chr22:20000000-21000000`) †

The target 1-Mb window contains 29,874 variant records across 3,202 samples.

| Operation / tool | Output | Wall time | Peak RAM |
| --- | --- | ---: | ---: |
| **Warptile `query --mode summary`** | Allele summary TSV (29,874 rows) | **0.03 s** | 44 MiB |
| **Warptile `export --format bcf`** | Full 3,202-sample BCF | 1.05 s | 1.1 GiB |
| **Warptile `export --format vcf`** | Full 3,202-sample BGZF VCF | 1.12 s | 1.24 GiB |
| `plink2 --export vcf bgz` (from `pgen vzs` without `INFO`) | Full 3,202-sample BGZF VCF | **0.38 s** | 107 MiB |
| `bcftools view -r -Oz` (from `.bcf`) | Full 3,202-sample BGZF VCF | 1.91 s | 21 MiB |
| `bcftools view -r -Oz` (from `.vcf.gz`) | Full 3,202-sample BGZF VCF | 4.48 s | **18 MiB** |

## Reproducible commands

```bash
export RAYON_NUM_THREADS=16
WORK=$(mktemp -d /tmp/warptile-bench-XXXXXX)
trap 'rm -rf "$WORK"' EXIT

# 1. Build Warptile v0.6.2 (lean HPC binary)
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
