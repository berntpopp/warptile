# Biobank and Clinical Analytics Guide

These commands analyze a Warptile store directly, without exporting to VCF or PLINK first.

## Single-variant association (`warptile gwas`)

```bash
# Quantitative GWAS with covariates, Blom rank-normalization, and REGENIE step-1 LOCO
warptile gwas --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv \
  --covar-names AGE,SEX,PC1,PC2 --rank-normalize --loco --out qt_gwas.tsv.gz

# Case-control GWAS; save step 1 for reuse
warptile gwas --store "$STORE" --traits status --case-control --covariates cov.tsv \
  --loco --save-loco step1.wloc --spa --firth-p-threshold 0.01 \
  --samples 'age >= 40 and batch != 3' \
  --where 'af(tested) >= 0.005 and callrate(tested) >= 0.98 and hwe(tested_controls) >= 1e-6' \
  --genotypes 'gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75)' \
  --min-gq 20 --max-p 1e-4 --out cc_gwas.tsv.gz
```

### Input tables

Phenotypes and covariates are tab-separated files with sample name (or `id:<number>`) in column 1,
followed by numeric or categorical columns. `NA`, `nan`, `.`, and empty cells are missing; `-9` is
treated as a number. Text covariate columns and numeric columns named in `--categorical` are
dummy-coded.

### Quantitative traits

Ordinary least squares with `N - k - 2` degrees of freedom. `N`, `AC`, `AN`, `BETA`, `SE`,
`T_STAT`, and `P` match `plink2 --glm hide-covar omit-ref` at biallelic autosomal sites
(multi-allelic sites are tested one allele at a time). Constant covariates are ignored and listed in
`constant_covariates_ignored`; collinearity (`r > 0.999` or `VIF > 50`) errors on covariates and
yields `NA` if triggered by a site's genotypes. Use `--rank-normalize` (Blom RINT) for skewed or
heavy-tailed traits to prevent rare-variant inflation. Without `--case-control`, every trait is
treated as quantitative (even a two-value column), and sex is not added automatically as a covariate
on `chrX`.

### Case-control traits

`--case-control` accepts `1`/`0`, `2`/`1`, or `case`/`control`. Each variant gets a logistic score
test; Firth regression follows when `P < 0.05` or when there are fewer than 10 cases or controls per
predictor.

- Where `TEST` is `FIRTH`, `BETA` and `SE` match `plink2 --glm firth`; `P` is from the penalized
  likelihood ratio. Where it is `SCORE`, they are one-step estimates from the score test, which differ
  from those of a fitted model.
- `FIRTH_APPROX` marks tests that kept covariate effects fixed. This applies at `P >= 0.1` with
  fewer than 10 cases or controls per predictor and at least 1,000 samples; `--exact-firth` turns
  it off.
- `TEST` is `NA_FIRTH` and the statistics are `NA` if Firth's test found no maximum. `failed_firth_fits` in the
  closing JSON counts these tests, and a warning says so.
- `--fast-firth` adds a faster approximation for sites with at most 10% carriers.
- `--spa` is for unbalanced traits. It uses the score test up to `|Z| = 2`, then a saddlepoint
  approximation, then exact Firth below `--firth-p-threshold` (default `0.01`).

Output includes per-group counts and `P_MISSING` (Fisher's exact test for differential missingness).

### Genetic models, conditioning, related samples, and LOCO

- **Models and conditioning**: `--model additive|dominant|recessive|hetonly|genotypic` (2-df joint
  additive + dominance; for case-control traits a score test, and Firth's likelihood ratio test
  where its p-value is below `0.05` or there are few cases) and `--condition chr:pos:ref:alt,...` (1-based).
  With fewer than 10 cases or controls per predictor, `genotypic` fits every allele with Firth's method, without the
  approximation of the other models: for 3,202 people, 80 cases and 10 covariates this took 18 times as long as with as
  many cases as controls.
  With `genotypic`, `T_STAT` belongs to both effects together and is never negative: `T_STAT^2 / 2` is the
  `F` statistic, or for case-control traits `T_STAT^2` the chi-squared statistic with two degrees of freedom.
- **Related samples**: Pass `--related related.tsv` (from `warptile relatedness`) for REML/GLS
  (quantitative) or `GMMAT` penalized quasi-likelihood (case-control). `GMMAT` underestimates the
  polygenic share of binary traits; when families have several cases, consider restricting to
  unrelated samples with `--keep`.
- **LOCO**: `--loco` runs REGENIE-style step-1 whole-genome ridge predictions (`--loco-sites
  100000`, `--loco-memory GB`), persisted via `--save-loco` and `--load-loco`
  ([spec](spec/wloc-v1.md)). A `.wloc` file works only with the same traits, covariates, sample set,
  QC filters, and unchanged store; any store commit invalidates it, and saved `.wloc` files must be
  deleted after a GDPR `--shred-subject` erasure, which does not reach files outside the store
  ([what it removes](cli-guide.md#subject-erasure-warptile-delete---shred-subject-id)).

### gVCF hom-ref quality

Some gVCF callers write `0/0` with `GQ=0` at uncovered sites, and by default such calls count as
called. Pass `--min-gq 20` (or `30`) to treat low-quality hom-ref calls as missing (`locus-gt`
stores do not store `GQ`, so `--min-gq` errors there).

### Survival, interaction, and output options

- `--survival-time TIME_COL --survival-event EVENT_COL` runs `SPACox` Cox proportional-hazards GWAS
  with saddlepoint calibration.
- `--interaction COVAR` tests `G x E` interaction with Huber-White HC3 robust sandwich SEs.
- Supports `--include-bed`/`--exclude-bed`, `--assume-hom-ref`, `--min-depth`, `--hard-calls`,
  `--no-allele-uid`, `.gz` BGZF output, and `--format gwas-ssf`
  ([GWAS-SSF notes](gene-tests-and-standards.md)).

## Gene-based testing and federated meta-analysis (`gene-test`, `meta-gene`)

See [Gene tests and standard formats](gene-tests-and-standards.md) for mask calibration details.

```bash
# Reuses step1.wloc fitted above on the same trait, covariates, sample filter, and QC
warptile gene-test --store "$STORE" --traits status --case-control --covariates cov.tsv \
  --loco --load-loco step1.wloc --spa --samples 'age >= 40 and batch != 3' \
  --genotypes 'gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75)' --min-gq 20 \
  --mask lof=HC --mask 'damaging=HC,missense_variant+CADD_PHRED>=20' \
  --control-mask syn=synonymous_variant --exclude-from-gene-p syn \
  --exclude-bed giab_segdups.bed --genes @panel_genes.txt \
  --max-af 0.01,0.001 --rare-in gnomADe_AF=0.001 --gene-p \
  --staar-weights CADD_PHRED:phred,AlphaMissense:prob \
  --gene-priors ngs_prior --out genes.tsv
```

- **Tests**: Burden (`P_BURDEN`, `BETA`, `SE`), `P_SKAT`, `P_ACATV`, `--skat-o`, `--gene-p`
  (REGENIE `SBAT` + omnibus `P_GENE`), `--staar-weights` (`P_STAAR_O`), and
  `--recessive-compound-het`, which counts people who are homozygous, hemizygous, or carry at least
  two rare heterozygous variants in the gene. People whose variants are all known to lie on the same
  haplotype are not counted; unphased pairs are.
- **Masks and regions**: Combine `--mask`, `--mask-where`, noncoding `--mask-bed NAME=FILE`, or use
  `--regions BED` or REGENIE `--set-list` + `--anno-file` + `--mask-def`.

### Collapsing, control masks, and priors

- `--collapse-copies N` pools variants with at most `N` copies before SKAT, SKAT-O, and ACAT-V. The
  default is `1` (singletons only); `0` disables pooling and `10` restores the previous default.
  Pass `--rank-normalize` for skewed quantitative traits.
- `--control-mask` and `--exclude-from-gene-p` run negative-control masks in the same pass while
  excluding them from `MASK = ALL` omnibus `P_GENE` and `--export-summary`.
- `--gene-priors FIELD|FILE` (`--prior-power 3.0`, `--prior-floor 0.05`) weights genes by prior
  evidence and reports weighted Benjamini-Hochberg FDR (Genovese et al.; `PRIOR_W`, `Q_BH`, `Q_WBH`)
  per `(TRAIT, MASK, MAX_AF)`.

### Federated meta-analysis (`meta-gene`)

Each cohort exports summary scores and LD covariance without individual-level data
(`gene-test --export-summary cohortA [--export-min-mac 5]`), then combines them:

```bash
warptile meta-gene --input cohortA,cohortB --collapse-copies 1 --staar-o --out meta_genes.tsv
```

Accepts Warptile summary prefixes or `BRaVa`/`MetaSTAARlite` `.sumstats.tsv` + `.cov.tsv`
(`--cov` or `--assume-independent`).

## Polygenic risk scores (`warptile prs`)

```bash
warptile prs --store "$STORE" --weights pgs_weights.tsv --out scores.tsv
```

Computes polygenic scores for one or more traits, using `.wdos` dosages when available (unless
`--hard-calls` is set). Missing genotypes default to cohort mean imputation (`--no-mean-imputation`
scores them as `0`). Haploid male calls on `chrX` contribute `0` or `1`.

Each row of the weights is `TRAIT CHROM POS REF ALT WEIGHT`, with the weight of `ALT`. For a single base, the row
may name the two alleles the other way round than the store: it then counts the copies of the reference base, as
`plink2 --score` does for a weight of `REF`. That is what is left without the copies of all other bases at the
position and of `*`. `reference_weight_rows` of the status says for how many rows this was so. Alleles are those
of the forward strand.

Other rows that match no stored allele do not count, and a warning says how many there are. Insertions and deletions
are not turned round: where the store has `AT>A`, a row `A AT` may be the same variant or an insertion that the store
does not have. The warning says how many rows this concerns. If you know
that they are the same variant, write the row as the store has it and change the sign of its weight: all scores then
differ by the same constant, if no genotype is missing.

## Kinship, LD, PCA, and ancestry (`relatedness`, `ld`, `pca`, `ancestry`)

```bash
warptile relatedness --store "$STORE" --min-gq 20 --out related.tsv --unrelated keep.txt --pedigree fam.ped
warptile ld --store "$STORE" --keep keep.txt --indep-pairwise 1000kb 1 0.1 --out pruned.tsv
warptile pca --store "$STORE" --keep keep.txt --alleles pruned.tsv --components 10 --loadings ref.wpc --out pcs.tsv
warptile pca --store "$STORE" --project ref.wpc --oadp --out projected_pcs.tsv
warptile ancestry --store "$STORE" --reference ref.wpc --oadp --hierarchical --assay wgs --save ancestry --out anc.tsv
```

- **`relatedness`**: KING-robust kinship matching `plink2 --make-king-table` (`--min-kinship
  0.0442`, `--min-maf 0.01`, `--min-call-rate 0.95`, `--max-sites 500000`). Supports `--bed`,
  `--alleles`, `--where`, `--all-contigs`, `--assume-hom-ref`, and `--pedigree` swap detection.
- **`ld`**: LD pruning (`--indep-pairwise`), GWAS clumping (`--clump gwas.tsv --clump-p1 1e-4
  --clump-p2 0.01 --clump-r2 0.5 --clump-kb 250`), and sparse upper-triangle LD matrix export
  (`--export-matrix ld.npz --matrix-format tsv|coo|mtx|npz --matrix-window-kb 1000 --matrix-min-r2
  0.01 [--include-diagonal]`, readable with `scipy.sparse.load_npz`).
- **`pca` and `ancestry`**: `pca` fits PCs on `--keep` and projects remaining samples. `--oadp`
  corrects the shrinkage of projected samples (online augmentation, decomposition, and Procrustes);
  `--labels` embeds reference labels in `--loadings`. `ancestry` reports genetic similarity to
  reference groups ([spec](spec/ancestry.md)). It does not report ethnicity or identity;
  intermediate or admixed genomes stay `unassigned`. Supports `--assay wgs|exome|array` and
  `--hierarchical` sub-population calibration.

## Sex check and runs of homozygosity (`sex-check`, `roh`)

```bash
warptile sex-check --store "$STORE" --pedigree family.ped --out sex.tsv
warptile roh --store "$STORE" --preset exome --out roh.tsv --totals roh_totals.tsv
```

- **`sex-check`**: Infers sex independently of stated sex from non-PAR `chrX` (`X_F`,
  `X_HET_PER_HOMALT`), `chrY` (`Y_CALLED`), and normalized depth (`X_DEPTH`, `Y_DEPTH`, `Y_READS`
  from `warptile coverage` or capsule median `DP`; `--no-genotype-depth` skips capsule reads).
  Detects `X0`, `XXY`, `XYY`, `XXX`, mosaics (`KARYOTYPE=NA`), and possible sample contamination
  (`SEX=unclear`). Without depth or `chrY` data, haploid non-PAR `chrX` calls (`X_HAPLOID`) indicate
  a male sample if at least three 5-Mb regions agree; otherwise the result is `unclear`.
- **`roh`**: Multi-sample ROH calling ([spec](spec/roh.md)) with `--preset wgs|exome|short-run`
  (setting `--min-length`, `--min-sites`, `--max-gap`, and `--ld-window-bp`), `--fixed-af` for small
  cohorts, `--autosome-length`, and per-sample `F_ROH` via `--totals`.

## Clinical trios and proband diagnostics

```bash
warptile compound-het --store "$STORE" --where 'impact >= HIGH' --pedigree fam.ped --out comphet.tsv --pairs pairs.tsv --genes by_gene.tsv --by cases,controls
warptile de-novo --store "$STORE" --where 'rare(gnomADe_AF, 0.0001)' --pedigree fam.ped --out denovo.tsv --counts trio_counts.tsv
warptile upd --store "$STORE" --pedigree fam.ped --out upd.tsv --counts upd_counts.tsv
warptile heteroplasmy --store "$STORE" --pedigree fam.ped --min-fraction 0.01 --out mt.tsv
warptile diagnose --store "$STORE" --phenopacket proband.json --pedigree fam.ped \
  --hpo-genes genes_to_phenotype.txt --hpo-obo hp.obo --annotation default --out ranked.tsv
```

- `compound-het` ([spec](spec/compound-het.md)) classifies `hom`, `hemi`, `trans` (proven),
  `possible` (unphased het pair), and optional `--cis`.
- `de-novo` ([spec](spec/de-novo.md)) classifies `new`, `possible_mosaic` (`--parent-reads`), and
  `reads_unknown` with configurable `--child-gq`/`dp`/`ab` and `--parent-gq`/`dp`.
- `upd` ([spec](spec/upd.md)) calls isodisomy and heterodisomy; `heteroplasmy`
  ([spec](spec/heteroplasmy.md)) compares mother–child mitochondrial allele fractions.
- `diagnose` ranks a proband's variants by phenotype match (GA4GH Phenopacket/HPO Resnik
  similarity), variant scores (`.wann`, `.wtl.ann`, or `--scores-tsv` + `--index-scores`), frequency
  in the store (`--max-internal-af`, `--max-dominant-af`, `--max-internal-hom`), and inheritance
  (phase-verified compound-het, de novo, ROH, and UPD).

## Somatic oncology, tandem repeats, methylation, and structural-variant QTLs

- **Panel of normals and somatic analysis (`pon`, `somatic`)**:
  ```bash
  warptile pon build --input normals.json --output pon.wpon --min-normals 2 --min-vaf 0.01
  warptile somatic filter --input calls.json --pon pon.wpon --callable-bp 35000000 --out somatic.json
  warptile somatic cna --input bins.json --purity 0.7 --ploidy 2.0 --sex F --out cna.json
  warptile somatic signatures --input somatic.json --out cosmic_sbs96.json
  ```
  Supports tumor-normal, `--tumor-only`, and `--ctdna` data. `filter` applies tumor and normal
  likelihoods, strand and read-orientation bias filters, a panel of normals, and reports TMB. `cna`
  calls copy number and LOH, and `signatures` fits COSMIC v3.4 SBS96 signatures.
- **Tandem repeats (`warptile tr`)**: Import `TRGT`, `ExpansionHunter`, or `GangSTR` VCFs into
  encrypted per-contig `.wtr` shards and query cohort repeat-length outliers:
  ```bash
  warptile tr ingest --store "$STORE" --input sample1.trgt.vcf.gz
  warptile tr query --store "$STORE" --trid FMR1_CGG --min-z 3.0 --pathogenic-only --out outliers.tsv
  warptile tr stats --store "$STORE" --out tr_stats.tsv
  ```
- **Haplotype-resolved methylation (`warptile meth`)**: Import `modkit` or `pb-CpG-tools` `bedMethyl`
  tracks (`unphased`, `hap1`, `hap2`; `m5mc`/`m5hmc`) and test allele-specific methylation (Fisher's
  exact test) and samples with unusual methylation:
  ```bash
  warptile meth ingest --store "$STORE" --input sample1.hp1.bedmethyl.gz --sample S1 --haplotype hap1
  warptile meth query --store "$STORE" --bed imprinting_dmrs.bed --asm-threshold 0.30 --out meth.tsv
  ```
- **Structural-variant QTLs from pangenome graphs (`warptile gbz svqtl`)**:
  ```bash
  warptile gbz svqtl --input svqtl_input.json --min-maf 0.01 --out svqtl.json
  ```
