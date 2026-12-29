# Biobank & Clinical Analytics Guide

Warptile runs population-scale association testing, rare-variant collapsing, ancestry/kinship QC,
clinical trio diagnostics, somatic oncology, tandem-repeat, and methylation analyses directly over
`.wtl` Super-Tiles without intermediate VCF/PLINK conversion.

## Single-Variant Association (`warptile gwas`)

```bash
# Quantitative GWAS with covariates, Blom rank-normalization, and REGENIE Step-1 LOCO
warptile gwas --store "$STORE" --phenotypes traits.tsv --covariates cov.tsv \
  --covar-names AGE,SEX,PC1,PC2 --rank-normalize --loco --out qt_gwas.tsv.gz

# Unbalanced binary GWAS: fit & save Step-1 LOCO (step1.wloc) with 3-tier SPA -> exact Firth
warptile gwas --store "$STORE" --traits status --case-control --covariates cov.tsv \
  --loco --save-loco step1.wloc --spa --firth-p-threshold 0.01 \
  --samples 'age >= 40 and batch != 3' \
  --where 'af(tested) >= 0.005 and callrate(tested) >= 0.98 and hwe(tested_controls) >= 1e-6' \
  --genotypes 'gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75)' \
  --min-gq 20 --max-p 1e-4 --out cc_gwas.tsv.gz
```

- **Phenotype & covariate table format**: Tab-separated files with sample name (or `id:<number>`)
  in column 1 followed by numeric (or text categorical) columns. `NA`, `nan`, `.`, and empty cells
  are missing; `-9` is treated as a number. Text covariate columns (and numeric columns named in
  `--categorical`) are dummy-coded.
- **Quantitative traits**: Ordinary least squares with `N - k - 2` df; `N`, `AC`, `AN`, `BETA`,
  `SE`, `T_STAT`, and `P` match `plink2 --glm hide-covar omit-ref` at biallelic autosomal sites
  (multi-allelic sites are tested one allele at a time). Constant covariates are ignored and
  reported in `constant_covariates_ignored`; collinearity (`r > 0.999` or `VIF > 50`) errors on
  covariates and yields `NA` if triggered by a site's genotypes. Use `--rank-normalize` (Blom RINT)
  for skewed or heavy-tailed quantitative traits to prevent rare-variant inflation. Without
  `--case-control`, every trait is treated as quantitative (even a two-value column), and sex is
  not automatically added as a covariate on `chrX`.
- **Case-control traits (`--case-control`)**: Accepts `1`/`0`, `2`/`1`, or `case`/`control`. Runs
  a logistic score test and escalates to Firth penalized likelihood-ratio regression when `P < 0.05`
  or `< 10` cases/controls per predictor (`BETA`/`SE` match `plink2 --glm firth`; `P` uses the
  penalized likelihood ratio). For traits with `< 10` cases or controls per predictor and
  `>= 1,000` samples, `FIRTH_APPROX` keeps covariate effects fixed where `P >= 0.1` unless
  `--exact-firth` is set (`--fast-firth` adds a second-order expansion for `<= 10%` carrier sites).
  For unbalanced biobank PheWAS, `--spa` runs a fast 3-tier cascade: Score (`|Z| <= 2`) ->
  partial-CGF Saddlepoint Approximation -> exact Firth below `--firth-p-threshold` (`0.01`). Emits
  per-group counts and missingness `P_MISSING` (Fisher's exact test).
- **Genetic models & conditioning**: `--model additive|dominant|recessive|hetonly|genotypic`
  (2-df joint additive + dominance) and `--condition chr:pos:ref:alt,...` (1-based).
- **Relatedness & LOCO**: Pass `--related related.tsv` (from `warptile relatedness`) for REML/GLS
  (quantitative) or `GMMAT` penalized quasi-likelihood (case-control; note that `GMMAT` is known to
  underestimate `polygenic_share` for binary traits, so `--keep` is often preferable when families
  have multiple cases) mixed models. Add `--loco` for
  REGENIE-style Step-1 whole-genome ridge predictions (`--loco-sites 100000`, `--loco-memory GB`,
  persisted via `--save-loco`/`--load-loco` `WLOC\x01`, [spec](spec/wloc-v1.md)). A `.wloc` file
  binds its exact traits, covariates, sample set, QC filters, and store manifest (`context_digest`),
  so reuse requires matching traits/covariates on an unchanged store; any store commit invalidates
  it, and saved `.wloc` files must be deleted after a GDPR `--shred-subject` erasure.
- **gVCF hom-ref quality (`--min-gq`)**: Some gVCF callers write `0/0` with `GQ=0` at uncovered
  sites, and by default such calls count as called—pass `--min-gq 20` (or `30`) to treat low-quality
  hom-ref calls as missing (`locus-gt` stores keep no `GQ`, so `--min-gq` errors there).
- **Survival (`SPACox`) & GxE interaction**:
  - `--survival-time TIME_COL --survival-event EVENT_COL` runs `SPACox` Cox proportional-hazards
    GWAS with saddlepoint calibration.
  - `--interaction COVAR` tests `G x E` interaction with Huber-White HC3 robust sandwich SEs.
- **Filtering & formats**: Supports `--include-bed`/`--exclude-bed`, `--assume-hom-ref`,
  `--min-depth`, `--hard-calls`, `--no-allele-uid`, `.gz` BGZF output, and `--format gwas-ssf`
  ([GWAS-SSF notes](gene-tests-and-standards.md)).

## Gene-Based Testing & Federated Meta-Analysis (`gene-test`, `meta-gene`)

See [Gene Tests & Standard Formats](gene-tests-and-standards.md) for mask calibration details.

```bash
# Reuses step1.wloc fitted above on the exact same trait (`status`), covariates, sample filter, and QC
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
  `--recessive-compound-het` (biallelic `hom_alt | hemizygous | >= 2` rare het burden collapse).
- **Masks & regions**: Combine `--mask`, `--mask-where`, noncoding `--mask-bed NAME=FILE`, or use
  `--regions BED` / REGENIE `--set-list` + `--anno-file` + `--mask-def`.
- **Ergonomics & priors**:
  - `--collapse-copies N` (default `1` on `gene-test` and `meta-gene`) collapses singletons
    (`MAC <= 1`) into a super-marker while preserving `MAC >= 2` bidirectional signals (`0`
    disables; `10` reproduces legacy biobank collapsing). Always pass `--rank-normalize` for skewed
    quantitative traits.
  - `--control-mask` and `--exclude-from-gene-p` run negative-control masks in the same pass while
    excluding them from `MASK = ALL` omnibus `P_GENE` and `--export-summary`.
  - `--gene-priors FIELD|FILE` (`--prior-power 3.0`, `--prior-floor 0.05`) computes Genovese
    weighted Benjamini-Hochberg FDR (`PRIOR_W`, `Q_BH`, `Q_WBH`) per `(TRAIT, MASK, MAX_AF)`.
- **Federated meta-analysis (`meta-gene`)**: Export individual-free score vectors and LD covariance
  from each cohort (`gene-test --export-summary cohortA [--export-min-mac 5]`), then combine:
  ```bash
  warptile meta-gene --input cohortA,cohortB --collapse-copies 1 --staar-o --out meta_genes.tsv
  ```
  Accepts Warptile summary prefixes or `BRaVa`/`MetaSTAARlite` `.sumstats.tsv` + `.cov.tsv`
  (`--cov` or `--assume-independent`).

## Polygenic Risk Scores (`warptile prs`)

```bash
warptile prs --store "$STORE" --weights pgs_weights.tsv --out scores.tsv
```

Computes multi-trait scores ($\mathbf{X}\mathbf{W}$) over `.wtl` tiles (using `.wdos` dosages when
present unless `--hard-calls`). Missing genotypes default to cohort mean imputation
(`--no-mean-imputation` scores them as `0`). Haploid male calls on `chrX` contribute `0` or `1`.

## Kinship, LD, PCA & Ancestry (`relatedness`, `ld`, `pca`, `ancestry`)

```bash
warptile relatedness --store "$STORE" --min-gq 20 --out related.tsv --unrelated keep.txt --pedigree fam.ped
warptile ld --store "$STORE" --keep keep.txt --indep-pairwise 1000kb 1 0.1 --out pruned.tsv
warptile pca --store "$STORE" --keep keep.txt --alleles pruned.tsv --components 10 --loadings ref.wpc --out pcs.tsv
warptile pca --store "$STORE" --project ref.wpc --oadp --out projected_pcs.tsv
warptile ancestry --store "$STORE" --reference ref.wpc --oadp --hierarchical --assay wgs --save ancestry --out anc.tsv
```

- **`relatedness`**: Robust KING kinship matching `plink2 --make-king-table` (`--min-kinship
  0.0442`, `--min-maf 0.01`, `--min-call-rate 0.95`, `--max-sites 500000`). Supports `--bed`,
  `--alleles`, `--where`, `--all-contigs`, `--assume-hom-ref`, and `--pedigree` swap detection.
- **`ld`**: Supports LD pruning (`--indep-pairwise`), GWAS clumping (`--clump gwas.tsv --clump-p1
  1e-4 --clump-p2 0.01 --clump-r2 0.5 --clump-kb 250`), and sparse upper-triangle LD matrix export
  (`--export-matrix ld.npz --matrix-format tsv|coo|mtx|npz --matrix-window-kb 1000 --matrix-min-r2
  0.01 [--include-diagonal]`, `scipy.sparse.load_npz` compatible).
- **`pca` & `ancestry`**: `pca` computes PCs on `--keep` and projects remaining samples (pass
  `--oadp` with `--project` for Online Augmentation, Decomposition, and Procrustes projection to
  remove high-dimensional shrinkage bias; `--labels` embeds reference labels in `--loadings`).
  `ancestry` reports genetic similarity probabilities ([spec](spec/ancestry.md))—not ethnicity or
  identity—leaving intermediate/admixed genomes `unassigned`, with `--assay wgs|exome|array` and
  `--hierarchical` sub-population calibration.

## Sex Check & Runs of Homozygosity (`sex-check`, `roh`)

```bash
warptile sex-check --store "$STORE" --pedigree family.ped --out sex.tsv
warptile roh --store "$STORE" --preset exome --out roh.tsv --totals roh_totals.tsv
```

- **`sex-check`**: Infers sex independently of stated sex using non-PAR `chrX` (`X_F`,
  `X_HET_PER_HOMALT`), `chrY` (`Y_CALLED`), and normalized depth (`X_DEPTH`, `Y_DEPTH`, `Y_READS`
  from `warptile coverage` or capsule median `DP`; `--no-genotype-depth` skips capsule reads).
  Detects `X0`, `XXY`, `XYY`, `XXX`, mosaics (`KARYOTYPE=NA`), and possible sample contamination
  (`SEX=unclear`). Caller-assumed haploid non-PAR `chrX` calls (`X_HAPLOID`) without depth or
  `chrY` still provide strong male evidence on WES kits lacking `chrY` targets when consistent
  across `>= 3` 5-Mb regions; weak or inconclusive haploid calls remain `unclear`.
- **`roh`**: Multi-sample ROH calling ([spec](spec/roh.md)) with `--preset wgs|exome|short-run`
  (auto-configuring `--min-length`, `--min-sites`, `--max-gap`, and `--ld-window-bp`), `--fixed-af`
  for small cohorts, `--autosome-length`, and per-sample `F_ROH` via `--totals`.

## Clinical Trios & Proband Diagnostics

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
- `diagnose` ranks rare-disease candidates by combining GA4GH Phenopacket/HPO Resnik MICA scoring,
  `.wann`/`.wtl.ann` scores (`--scores-tsv` + `--index-scores`), Axis-3 internal cohort `AF`/`AN`
  filtering (`--max-internal-af`, `--max-dominant-af`, `--max-internal-hom`), phase-verified
  compound-het, de novo, ROH, and UPD.

## Oncology Somatic, Tandem Repeats, Methylation & SV-QTL

- **Panel of Normals & Somatic (`pon`, `somatic`)**:
  ```bash
  warptile pon build --input normals.json --output pon.wpon --min-normals 2 --min-vaf 0.01
  warptile somatic filter --input calls.json --pon pon.wpon --callable-bp 35000000 --out somatic.json
  warptile somatic cna --input bins.json --purity 0.7 --ploidy 2.0 --sex F --out cna.json
  warptile somatic signatures --input somatic.json --out cosmic_sbs96.json
  ```
  Supports matched tumor-normal, `--tumor-only`, and `--ctdna` duplex presets (TLOD/NLOD,
  `F1R2`/`F2R1` OxoG/FFPE, SOR, allele-exact `WPON\x01`, TMB, BAF/log2R CNA/LOH, and COSMIC v3.4
  SBS96 NNLS decomposition).
- **Tandem Repeats (`warptile tr`)**: Ingest `TRGT`, `ExpansionHunter`, or `GangSTR` VCFs into
  encrypted per-contig `.wtr` shards and query cohort repeat-length outliers:
  ```bash
  warptile tr ingest --store "$STORE" --input sample1.trgt.vcf.gz
  warptile tr query --store "$STORE" --trid FMR1_CGG --min-z 3.0 --pathogenic-only --out outliers.tsv
  warptile tr stats --store "$STORE" --out tr_stats.tsv
  ```
- **Haplotype-Resolved Methylation (`warptile meth`)**: Ingest `modkit`/`pb-CpG-tools` `bedMethyl`
  tracks (`unphased`, `hap1`, `hap2`; `m5mc`/`m5hmc`) and test allele-specific methylation (Fisher
  exact ASM) and cohort epi-outliers:
  ```bash
  warptile meth ingest --store "$STORE" --input sample1.hp1.bedmethyl.gz --sample S1 --haplotype hap1
  warptile meth query --store "$STORE" --bed imprinting_dmrs.bed --asm-threshold 0.30 --out meth.tsv
  ```
- **Dark-Gene Pangenome SV-QTL (`warptile gbz svqtl`)**:
  ```bash
  warptile gbz svqtl --input svqtl_input.json --min-maf 0.01 --out svqtl.json
  ```
