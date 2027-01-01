# Gene Tests & Standard Formats (`gene-test`, `GWAS-SSF`, `VRS 2.0`, `RO-Crate`)

Companion to [README.md](../README.md).

### Standard formats and run records

```bash
warptile gwas --store "$STORE" --traits status --case-control --format gwas-ssf --out status.tsv \
  --run-record status-ro-crate-metadata.json
warptile export --store "$STORE" --format vrs --reference GRCh38.fa.gz --output alleles.vrs.tsv
```

- `--run-record FILE` works with every command. It writes version, all options including defaults, the
  status, and size and SHA-256 of the input and output files as an `RO-Crate` (Process Run Crate 0.5). It
  leaves out directories, the location of the store, and who ran it.
- `gwas --format gwas-ssf` writes the format of the GWAS catalog, for one trait. The effect allele is `ALT`.
- `export --format vrs` writes GA4GH `VRS` 2.0 identifiers, equal to those of the reference library
  `ga4gh.vrs`. It needs the genome, because an insertion or deletion in a repeat has one identifier however
  it is written. Alleles whose `REF` differs from the genome get none and are counted.

### Gene tests (`gene-test`)

```bash
warptile gene-test --store "$STORE" --phenotypes status.tsv --case-control --covariates covariates.tsv \
  --mask lof=HC --mask 'damaging=HC,missense_variant+CADD_PHRED>=20' \
  --max-af 0.01,0.001 --rare-in gnomADe_AF=0.001 --out genes.tsv
```

- Needs an annotation (`annotate --input`) but no annotated or multi-sample VCF. A mask names the
  effects to test together: terms separated by `,` are alternatives, `+` joins conditions. Quote masks
  with `>`. The default is `high=HIGH` and `high_moderate=HIGH,MODERATE`. `--mask-where 'NAME=EXPR'` takes a filter.
- `--regions FILE` tests the regions of a `BED` file. `--set-list`, `--anno-file` and `--mask-def` read the files of REGENIE.
- An effect counts only for its gene. Without a score an allele fails a limit; without a population frequency it is rare.
- `--loco` accounts for the other chromosomes as in `gwas`. `--gene-p` adds SBAT and `P_GENE`, the `GENE_P` of REGENIE.
- `P_BURDEN` tests the largest dosage over the alleles, with `BETA` and `SE`. `P_SKAT` allows effects in
  both directions and `P_ACATV` finds a few strong alleles among many; both weight alleles by frequency
  (`--weights`), as does SKAT-O (`--skat-o`). `P` combines the three, and the line `ALL` combines the masks and limits of a gene.
- `--collapse-copies N` (default `1` on both `gene-test` and `meta-gene`) collapses alleles with `MAC <= N`
  into one super-marker for SKAT, SKAT-O, and ACAT-V. The default `1` collapses singletons only so
  bidirectional `MAC >= 2` signals are preserved on clinical WES cohorts; `0` disables collapsing, and `10`
  reproduces legacy biobank collapsing. The closing JSON reports `collapse_copies`, `multi_allele_rows`,
  and `fully_collapsed_rows`, and logs a warning if at least half of multi-allele rows fully collapse.
- `failed_firth_fits` in the closing JSON counts the tests of an allele or a set of a case-control trait for which
  Firth's test found no maximum, such as with a covariate that has an extreme value in a case. `ALLELES` counts such
  alleles, but SKAT, SKAT-O, ACAT-V and STAAR-O leave them out, and a warning says so.
- `--control-mask NAME=TERMS` (repeatable) and `--exclude-from-gene-p NAMES` test negative-control
  calibration masks (such as `N=synonymous_variant`) in the same single pass while strictly excluding them
  from `MASK = ALL` omnibus `--gene-p` combinations and from `--export-summary` federated exports.
- `--include-bed BED` and `--exclude-bed BED` (repeatable on both `gene-test` and `gwas`) compose 0-based
  BED interval filters with `--where`, `--mask`, `--rare-in`, and `--genes` (unlike `--regions`), e.g. to
  mask GIAB low-mappability / segmental-duplication regions such as `PKD1` exons 1–33. For VEP
  annotations, pair with `warptile annotate --transcripts-with CANONICAL` so non-canonical transcripts
  (such as `cds_end_NF`) do not promote canonical intronic indels to `LOF=HC`.
- Alleles with a genotype in less than 90% of the cases or of the controls are left out
  (`--min-call-rate`, column `LOW_CALL_RATE`), because such differences look like association.
- `SKAT` without the corrections below equals the R package on its test cohorts. By default the tests are
  corrected for few cases. Under the null with legacy `--collapse-copies 10` (85 cases among 3,202 people),
  `P < 0.001` was 0.85 times as frequent as nominal. At the default `--collapse-copies 1`, normal or
  `--rank-normalize` quantitative traits and binary traits (Firth or `--spa`, tested at both 10% and 5%
  case prevalence, with `P_SKAT` conservative at 5% prevalence) are well-calibrated across all five tests
  (`P_BURDEN`, `P_SKAT`, `P_SKATO`, `P_ACATV`, `P`); un-normalized skewed or heavy-tailed quantitative traits
  inflate rare-variant gene tests (most strongly single-marker `P_ACATV` and combined `P` on `MAC 2..10`
  alleles; raising `--collapse-copies` reduces but does not remove this inflation), so always pass
  `--rank-normalize` for skewed or heavy-tailed quantitative traits.

