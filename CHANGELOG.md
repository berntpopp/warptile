# Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.7.0] - 2027-01-02

**Make your stores again from the source files.** Stores of version 0.6.2 and before can hold wrong genotypes, which
this version does not repair. See [getting started](docs/getting-started.md).

### Added

- `warptile export --split-alleles` writes one `vcf`/`bcf` record per allele. Without it, which alleles
  share a record depends on the chosen samples.
- `warptile ingest --bgen-alleles ref-first|ref-last` says which allele of a `BGEN` file is `REF`.
- SQL table `variants` has `end_1based`, the last base, also of symbolic alleles such as `<DEL>`.
- [docs/compatibility.md](docs/compatibility.md): what equals `bcftools` and `plink2`, what does not and why.

### Fixed

- **A half-called reference block after `--bulk-load`**: `0/.` on a block up to 1951 read `0/0` at 1951 if a line inside
  the block and the next one behind it were hom-ref, so that `AN` was too high.
- **Phase of two callers of one person**: `0/.` of one file could be written `0|.` if the other one had phased calls
  before it.
- **Half calls after `--bulk-load`**: equal half calls or haploid calls of neighbouring lines (`0/.` at 100
  and at 300) also applied to what another file of the same person said between them: `1/0` at 200 read
  `1/.`, `1/1` read `./1`, and `AN` and `AC` were too low. They now count at the lines of their file only.
  Files of two callers with single copies at the same place could also be exported with `1` for `./1`, or
  `0` for `0/.`, until the next compaction.
- **CNV callsets (`sv-rd`, `sv-sr`) beside an exome (`srs-wes`) of the same person**: each of them can now be replaced,
  deleted, set aside and exchanged alone in `clinical-dual` and `biobank-dual` stores, also in existing ones. In
  `locus-bcf` and `locus-gt` stores this is still refused, and the message names the way out.
  Deleting or replacing one of two such callsets with `--partition somatic` removed the calls of both.
- **Memory of `sql`**: a query holds at most half of the free memory. Before, it had no limit. Large sorts and
  groupings of plaintext stores continue in temporary files in `$TMPDIR` that only the owner can read. For
  encrypted stores nothing is written there, and a query above the limit fails and names it. `tsv` and
  `json` without `--out`, and `json` with it, are written while the rows arrive instead of at the end. In
  `json`, `rows` now comes first, with one row per line.
- **Two callers of one person, a half call and no call**: if one file had `0/.` or a single copy and the
  other `./.` for the same allele, each with a reference block there, `compact`, further imports and
  `delete --shred-subject` failed with `invalid own-record calls`. The half call now
  counts, before and after a compaction.
- **Erasing a person of a file with several people**: the CLI guide now says exactly what `delete --shred-subject`
  leaves, namely calls of the others that show positions and in `clinical-dual` stores also alleles that only the
  erased person had, and how to make a store without them. `delete` prints a note and sets
  `others_may_show_positions` when this can be so.
- **Reference calls lost after an erasure**: when a person of an `ingest --bulk-load` was erased, deleted or
  replaced, sites that only this person carried left the list shared by the file. The `0/0` calls of the others there
  were then lost, so that `AN` was too low, as soon as their callset became current again (`callsets --use`) or a CNV
  callset beside it changed. The list now keeps the bare position, without `REF`, `ALT` and `ID`. Sites removed by an
  older version do not come back; import the file into a new store.
- **`cn`, `qs`, `np`, `pe` and `sr` in `--where`**: they now come from the current callsets only.
  Before, a file stored with `--keep-current`, a `replace` of another technology or a `delete` could
  change or keep the values of a person. Several `--input` files, `--input-list` and files per chromosome
  stored none. `ingest --make-current` or `replace` with one file of a person adds them; for files per
  chromosome, which would replace the whole genome of the person, use a new store. Values of a version that was matched by sample
  name were filed under the next free person id and stayed after `delete --shred-subject`; the next ingest or
  delete removes them, unless that id was given to another person since. Older releases cannot read the
  new `sv_format.wsv`: after a change with this version, `cn` and the like need this version or a newer one.
- **Large deletions in regions (#86)**: `in_bed(...)`, `--regions` and `--bed`
  still left out `<DEL>`, `<DUP>` and other symbolic alleles without notice if they started in an
  earlier `64 kb` window than the region.
- **Rare allele frequencies**: `query --mode summary`, `qc --site-out`, `stats` and `diagnose` wrote frequencies
  with six decimals, so that one copy among more than 2,000,000 became `0.000000`. They now have at
  least six significant digits.
- **Reading while an ingest runs or after it crashed**: seen from another machine, its samples were
  listed, but their new variants were missing from `export`, `query` and `stats` without notice until the
  next command that changes the store.
- **Annotation of insertions (#86)**: of several `<INS>` with different lengths at one position, only the
  first got annotations. An input with `SVLEN` now goes to the insertion of this length, one without
  to all. Annotate again to add what is missing.
- **`gwas --case-control --model genotypic`** gave far too small p-values if cases and controls are
  unbalanced. Firth's likelihood ratio test now replaces the score test where its p-value is below
  `0.05` or there are few cases.
- **Missing genotypes of PGEN and BGEN files** became `0/0` if another variant at the position had a
  call, and `*` under a deletion of the same person. To correct them, import the file
  into a new store: a second import into the same one adds everybody again.
- **`prs` left out weights of the reference allele** without notice. It now counts the copies of a reference base if a
  row names `REF` and `ALT` the other way round (`reference_weight_rows`), like `plink2 --score`.
- **`prs` and `gwas` with imputed dosages** left out alleles of which nobody has a whole copy (`GT`), without
  notice. They now count, as in `plink2`, so that scores change and `gwas` tests more alleles.
- **`prs` warns of weights that match no stored allele**, and says how many would match an insertion or deletion
  with `REF` and `ALT` exchanged (`swapped_weight_rows`). They were left out without notice.
- **No-calls with `FORMAT/CN`** became carriers in the callsets of every tool. This now happens only for
  `<DEL>` and `<DUP>` of GATK gCNV files (`CN`, `NP` and `QS`), and ingest reports how often
  (`genotypes_called_from_cn`). To correct a store, import each other file with
  `CN` again with `ingest --make-current`, which replaces the genotypes of version 0.6.2 and older. Files per
  chromosome need a new store. Commands on an older store warn of this.
- **`export --regions`** left out symbolic alleles that start before the region and reach into it.
- **`SVLEN` in cohort `vcf` and `bcf` exports**: insertions of different lengths at one position could
  not be told apart, and became one allele when the file was imported.
- **`replace` in `locus-bcf` and `locus-gt` stores** dropped symbolic alleles without carriers although
  other samples are called for them.
- **A running Beacon** kept counting erased people until a restart, except for V9 stores, and failed after
  `compact` and `cleanup`. It now reopens every kind of store after a change.
- **Beacon with a consent registry** counted people of the registry who are not in the store.
- **`ingest --reference`**: a failed import with the wrong FASTA locked out the right one.
- **Beacon answers** say in `info` that `exists: false` can mean too few people (`--min-count`). Invalid
  bases and granularities get status 400, no longer an answer.
- **`ingest`** refuses options that belong to another input format, such as `--rgfa` with a VCF. They were
  ignored without notice.
- **Python `scan(region=...)`** left out symbolic alleles that start before the region and reach into it. It
  also refuses a list of alleles of an unknown version, which gave blank `ref` and `alt`. The first region of a contig takes
  longer than before, as its earlier alleles have to be looked through; later ones of the same store handle do not.
- **`callsets --use`** refused a CNV callset (`sv-rd`, `sv-sr`) that was set aside, in stores with capsules.
- **Damaged or crafted store files** can no longer take all memory when they are unpacked.
- **`s3://` stores**: an ingest no longer fails when S3 answers `409 Conflict` to a write once. Large objects on slow
  links no longer fail after 60 seconds: the limit is now for the time without progress, 60 seconds for an
  answer and 5 minutes for an upload.
- **Keyrings on filesystems without `flock`**: if a killed command left its lease, the error names the file to remove.
- **Traits without variance left**: `gwas`, also with `--related` or `--interaction`, and `gene-test` gave genome-wide
  significant p-values for a quantitative trait that is constant or fully explained by the covariates. These are now `NA`.
- **`meth assoc`** tested sites at which all people have the same methylation, which gave false p-values and a
  too high `lambda_gc`. It skips them.
- **Fisher's exact test** of `meth query` and `qc --group-by`: p-values could be too low with thousands of
  reads or people, because equally likely tables were left out.
- **Imprinting check of `diagnose`** counted reads twice if a person has haplotype tracks besides the
  combined one, which could flag a normal depth.
- **`diagnose --max-gnomad-af`** ignored `AF_grpmax_joint`, `AF_joint`, `AF_exomes` and `AF_genomes`. It now uses them, and
  warns if an annotation has no frequency that it knows.
- **`ingest` of BGEN files** warns that the first allele is taken as `REF`, as in UK Biobank files. `plink2` writes `REF`
  last by default; `REF` and `ALT` of such files were exchanged without notice. Import such a file into a
  new store with `--bgen-alleles ref-last`.
- **`replace`** ignored the `--max-spanning-del-bp` with which the callset was imported, so that the same file
  changed `*` alleles, `AN` and `AF` of other people. Imports now record the limit.
- **Cut-off VCF lines**: in files with one sample, a line without its sample column was stored as `./.`. Ingest now
  refuses it, as in files with more samples.
- **Cohort `vcf` and `bcf` headers** have the contig lengths of GRCh38, GRCh37 and T2T-CHM13 stores. They are
  left out if the assembly is only assumed: no `--coord-system` names another one than GRCh38 and no header of the
  input confirms it, or if a header has other lengths.
- **`AF` in cohort `vcf` and `bcf` exports** is `.` and no longer `0` if nobody is called (`AN=0`).
- **Regions with thousands separators** (`chr1:5,000-6,000`): the message about an unknown contig now names the reason.
- **`ingest` of text that is not VCF** says so, and no longer `empty input`.
- **Symbolic alleles with `END` before `POS`**: `ingest` warns and names the first line. They are still stored, with the length
  of `SVLEN` or `REF`.
- **`mean_af` of `stats`** could differ in its last digits from run to run.
- **Small effects**: `gene-test`, `meta-gene`, `gwas --interaction` and `meth assoc` wrote effects and standard errors
  with six decimals, so that those on a trait in small units became `0.000000`. They now have at least six
  significant digits.
- **`gwas --no-allele-uid`** was ignored with `--interaction` and `--survival-time`.
- **`sex` in `--where`, `--samples` and `--group`** now takes `M`, `F`, `male` and `female` besides `1` and `2`.
  `sex == F` found nobody.
- **`diagnose`** called heterozygous variants on `chrX` outside of the PARs `autosomal_dominant`. Their `INHERITANCE`
  is now `heterozygous_xl`; limits and score are the same.
- **`gbz svqtl`** left out traits in small units, such as `1e-8`, without notice.
- **`gwas --case-control`** and **`gene-test`** lost alleles that all cases and hardly any control have, with any
  `--model`: Firth's test gave up after 100 steps.
- **`gwas --case-control`** and **`gene-test`** count the tests for which Firth's test found no maximum
  (`failed_firth_fits`) and warn. `TEST` of `gwas` is then `NA_FIRTH`. SKAT, SKAT-O, ACAT-V and STAAR-O left such alleles
  out without notice.
- **`gwas`** and **`gene-test`** warn if a quantitative trait is constant or explained by covariates, so that all its
  results are `NA`.
- **A running Beacon applies changed consent files**: `--duo-registry` and `--duo-tokens` were read only at the
  start, so that people who had withdrawn were still counted. If a file is missing or invalid, queries now get status 503
  until it is repaired. An empty `--duo-tokens` map is refused also without `--duo-registry`. A change is also seen if the
  new file has the size and time of the old one, as after `cp -p`, and a broken file is not read for every request.
- **A running Beacon** answered status 400 for contigs that were added since its start.
- **Beacon**: a connection that sends no request is closed after 3 s, no longer 10 s, and `serve` warns if a public
  `--bind` address is open without `--duo-tokens`.
- **`sql --format tsv`**: a tab or line break in a value broke its row. They are now written as `\t`, `\n` and `\r`, and
  a backslash as `\\`.
- **`annotate --vep`** says that alleles without annotation are sent to VEP again only with `--force-full-refresh`.
- **A killed `annotate --vep`** left VEP running and its list of sites in the temporary folder.
- **Repeat catalogs**: an unreadable entry of their folder is an error, no longer a missing contig.

### Changed

- **Two callers of one person (`srs-wes`, `sv-rd`, `sv-sr`), one with a missing or half call**: for each allele, a call
  with the allele now wins over one without it, then a complete call over a half call, and any call over no call.
  Before, `0/1` beside `./.` with a reference block there read `./.`, and `0/1` beside `0/.` read `./1`. Calls that
  differ are joined as before (`0/0` and `0/1` give `0/1`, `0/0` and `./1` give `./1`), see
  [docs/compatibility.md](docs/compatibility.md#several-callers-of-one-person). Inside one file, `./.` on the record of
  an allele still wins over a reference block. To correct a person of an existing store, import the files into a new
  one. `status` shows `ingest_rules_version: 3` for what was imported by the new rule. Importing a CNV callset beside
  stored ones takes longer for this, about 2.1 instead of 1.4 s for one person among 3,202 on 12 Mb of chr22.
- **`callsets`** and `callsets --compare` show a CNV or SV callset with the `--modality` it was stored with, `sv-rd` or
  `sv-sr`. They showed `srs-wes`.
- **Faster `sql`**: `variants` takes its counts from the stored window summaries, as `stats` does, and
  reads a whole window at once where they do not apply, as `genotypes` always does now. Before, both
  evaluated one allele at a time. Only the selected columns are computed. `tiles_decoded` in
  `--format json` is `0` for windows with a summary.
- **Faster `gwas`, `pca` and `ld`**: windows with spanning deletions are told apart before their
  callability is read.
- **Faster `qc`**: it skips homozygous reference genotypes and counts kinship on all threads.
  `inbreeding_f` in `--format json` can differ in its last digits if genotypes are missing.
- **Smaller stores without `GQ`**: tiles no longer list the calls of alleles with 512 carriers or more
  that have no `GQ`. Older versions read the new tiles.
- **Less memory to ingest many files**: the first step of a wave is sized for genomes.
- **Faster `biobank-dual` import** of whole cohorts, with less memory: 108 instead of 120 s for 3,202 people on chr22.
- **Faster `somatic filter`** for deep sequencing, and **faster `somatic cna`** for long contigs: their time no longer
  grows with the square of the reads and bins.
- **`cn`, `qs`, `np`, `pe` and `sr` in `--where`** are those of one carrier in the whole expression. Before, a nested `or`,
  `abs(...)` and a comparison of two of them joined values of different carriers. This changes two
  expressions: `not (np < 5)` now selects alleles with a carrier of at least 5, before those without any
  carrier below 5, and `missing(qs)` those with any carrier without `QS`, before those with none that has it.
- **Smaller stores from per-chromosome files of one cohort**: they become tiles at once instead of a
  log, with less memory. For an older store,
  `warptile compact --stripe 0 --force` and `warptile cleanup` do the same.
- **Faster import of cohorts from stdin and URLs**: more than 16 samples are imported all at once, as from a
  file.
- **CI builds once per profile**: `lint`, `test-libs`, `test-cli` and `release` replace eleven jobs that
  mostly compiled the same crates again. `release` (release-mode tests, `gs://` fault injection, Python
  wheel) runs on pushes to `main` and on demand, no longer on pull requests; `make release-check` runs
  the same locally; bcftools parity runs on
  both. Changes that only touch documentation run the hygiene checks only.
- **`make ci-check` runs everything CI runs for a pull request**, with the same `make` targets: it now
  includes spelling, workflow and shell checks, dependency checks, Clippy without default features and
  Rust 1.95. `make dev` enables a pre-push hook with the checks that need no tests.
- **Faster test builds**: the integration tests of `warptile-catalog`, `warptile-analytics` and
  `warptile-io` are one binary per crate (`tests/all.rs`) instead of 53. A new test file there needs
  a `mod` line; `make quality` reports a missing one. Dev and test builds of the library crates use
  `opt-level = 1`. Select a file with
  `cargo nextest run -p warptile-catalog cleanup::`.
- **Smaller `warptile-codec`**: the unused modules `fsst` (`FsstSymbolTable`, `WIDX`), `snv` and `roaring_view_lut` are
  gone from the library. No store ever held their data.
- **Smaller `warptile-catalog`**: `shard_staging`, the writers of window summary deltas and their types are gone from the
  library. No command called them. Stores that list such deltas are read as before.
- **`make parity` compares every genotype** of a cohort export with its source after `bcftools norm -m -any`, also missing
  and haploid ones, and prints the version of bcftools. Before, it compared only `AC` and `AN`.
- **Benchmarks on equal terms**: the README compared a PCA on pruned alleles with `plink2` on all of them, and sizes of files
  with and without `INFO`. With the same pruning both tools are equally fast. `plink2` was missing for region exports.

## [0.6.2] - 2026-12-30

### Added

- **Non-masking SV modalities (`sv-rd`, `sv-sr`) and reciprocal-overlap clustering (#87)**:
  Added `CallsetDomain` (`All`, `SvReadDepth`, `SvSplitRead`) and `--modality sv-rd` / `sv-sr`
  so read-depth and split-read structural-variant callsets can be co-ingested alongside `srs-wes`
  SNVs for the same subject without masking SNV callability or allele numbers, enabling native
  SNV + CNV `compound-het` detection while protecting active sibling domains on retire/replace.
  Added opt-in `--sv-cluster-ro <f64>` deterministic reciprocal-overlap clustering per
  `(contig, SVTYPE)` (preferring informative symbolic ALT tokens over generic `INFO/SVTYPE=CNV`)
  across single-file, `--bulk-load`, and `--input-list` ingest.
- **Per-sample SV `FORMAT` metrics in `--where` (#87)**: Parsed `CN`, `QS`, `NP`, `PE`/`PR`,
  and `SR` across `locus-bcf`, `clinical-dual`, and `biobank-dual`, persisted carrier metrics in
  AEAD-encrypted/Zstd `warptile_meta/sv_format.wsv` (0 bytes on SNV-only stores, synchronized via
  shared store files and pruned on subject erasure/replace), and exposed `cn`, `qs`, `np`, `pe`,
  and `sr` in `--where` with joint per-carrier conjunction evaluation across `query`, `gene-test`,
  `compound-het`, and `export`.
- **Cross-kit SV `meta-gene --mode gene-burden` and `--max-spanning-del-bp` (#86)**: Added
  `meta-gene --mode variant|gene-burden` computing per-cohort LD-adjusted gene burden `(U_k, V_k)`
  pooled by fixed-effect inverse-variance weighting for cross-kit SV cohorts with shifted exon
  boundaries, and `--max-spanning-del-bp` (default `1_000_000` bp) to prevent multi-Mb `<DEL>`
  calls from generating millions of `Fact::Star` records while preserving their full allele span.

### Fixed

- **Symbolic `VARIANT_ID` disambiguation, `Fact::Star` SV unmasking, and export caching (#86)**:
  Formatted exported symbolic `VARIANT_ID`s with `END` (`chrom:pos-end:ref:alt`) and `<INS>`
  `SVLEN` (`chrom:pos+svlen:ref:<INS>`) across `.sumstats.tsv`, `.cov.tsv`, and `#QC_DROPPED`
  (with legacy v0.6.1 harmonization and per-gene collision disambiguation) so co-located nested
  SVs no longer collide in `meta-gene`. Cleared inferred `Fact::Star` on structural variants
  (`span >= 50 bp` or `|svlen| >= 50`) in `gene-test`, and cached null models, marker projections,
  and pairwise covariances in `GeneExportCache` to eliminate redundant $O(G \cdot V^2)$ work.
- **Signed `<INS>` `SVLEN` persistence and span-aware `--regions` / `--mask-bed` (#86)**:
  Preserved signed `SVLEN` in `alleles.wmeta` v2 (`FLAG_HAS_SVLEN = 0x04`, decoded by both CLI
  and `warptile-py`, 0 bytes on SNVs) and in VEP export for `<INS>` records; fixed `gene-test`
  `--regions` and `--mask-bed` to match flanking SVs across window boundaries by `[pos, pos + span)`.
- **GATK gCNV autosomal `GT` normalization (#87)**: Normalized single-digit autosomal gCNV `GT`
  and `./.` + explicit `FORMAT/CN` calls (`CN=0` `<DEL>` / `CN>=4` `<DUP>` -> `1/1`, `CN=1`
  `<DEL>` / `CN=3` `<DUP>` -> `0/1`) to diploid while keeping non-PAR `chrX`/`chrY` haploid calls
  and missing `CN=.` no-calls intact.

## [0.6.1] - 2026-12-30

### Fixed

- **SKAT / SKAT-O kurtosis degrees-of-freedom collapse (#85)**: Fixed `Mixture::tail` and
  `Kernel::skat_with_mixture` / `skat_o_with_zero` so single-variant (`M = 1`) gene tests always
  evaluate the exact $\chi^2_1$ tail (`P_SKAT == P_SKATO == P_BURDEN`), degrees of freedom stay
  bounded at `>= 1.0`, and Lee et al. (2012) upper-tail kurtosis scaling applies only when
  $Q > \mathbb{E}[Q]$ (retaining kurtosis conservatism on `M >= 2` SKAT-O conditional remainders).
- **Explicit `./.` preservation under `--assume-hom-ref` (#83)**: Variant-only VCF ingest across
  `clinical-dual` and `locus-bcf` now records 1-bp `Band0Uncallable` intervals for explicit `./.`
  and `.|.` genotypes so `--assume-hom-ref`, `--assume-hom-ref-bed`, and
  `--assume-hom-ref-coverage` never promote explicit no-calls to `0/0`.
- **`ingest` subject IDs & duplicate protection (#83)**: Omitting `--subject-id` now auto-increments
  from the store's highest active/shredded subject ID across VCF, PAF, and graph ingest, refuses
  duplicate active sample names unless `--subject-id` or `--samples` is passed, and prevents silent
  `SampleTable` name overwrites while preserving explicit `replace --allow-sample-rename` and
  interrupted-replace recovery.
- **Multi-cohort AF, depth filtering & QC parity (#82)**: `gene-test --max-af` now computes allele
  frequencies over the tested subject subset in $O(1)$ / bitplane time rather than whole-store `N`;
  `--min-depth` propagates to named cohort tags in `--where` (e.g. `callrate(cohort)`,
  `af(cohort)`) and is wired across `pca`, `ld`, `qc`, `stats`, `query --mode summary`, and
  `export`; `qc` on a sample subset preserves exact callability, missingness, hom-ref, and ROH
  counts.
- **VEP incremental annotation hardening (#83)**: Changing VEP flags, plugins, `--custom` sources,
  or transcript options on an existing layer now refuses silent full rebuilds with the exact
  parameter diff unless `--force-full-refresh` (alias `--full-refresh`) is passed; fast pre-flight
  checks validate VEP executables, `--custom` indices (`.tbi`/`.csi`, skipping `###CHR###`
  templates), and plugin paths (supporting LOFTEE `key:value` syntax and `--skip-preflight` for
  containerized VEP); incremental `--vep` after `--merge` preserves merged columns; streaming
  `StreamJoin` bounds annotation ingest memory.

### Added

- **Meta-analysis & gene-test ergonomics (#84)**: `meta-gene` keys blocks by normalized
  `(gene, gene_id, mask, trait)` (stripping Ensembl version suffixes and handling legacy `.`
  `GENE_ID` / 4-field `#QC_DROPPED` lines without over-padding), streams large inputs through
  FNV-1a hash-partitioned buckets for bounded RSS, and tests `IS_CONTROL=1` calibration masks
  exported by `gene-test --export-control-masks` while excluding them from `MASK = ALL`.
  `gene-test` performs upfront quasi-complete separation diagnosis naming the offending trait and
  covariate(s) and supports `--skip-failed-traits`.
- **Multi-kit `srs-wes` & per-subject coverage hom-ref (#83)**: `srs-wes` `AssayScope` widens to
  the union of explicit capture-kit BEDs (refusing `FullGenome` + BED mismatches), and
  `--assume-hom-ref-coverage` restricts absent-site `0/0` promotion per subject using `.wcov`
  tracks (propagating I/O errors, caching windows concurrently, and invalidating LOCO `.wloc`
  digests). Added `ingest --prune-superseded` for immediate reclamation of superseded generation
  blobs.
- **Multi-cohort `--where`, `gwas`, `qc --group-by`, and CLI ergonomics (#82)**: `--where` now
  supports operand-vs-operand comparisons (`af(c1) > af(c2)`) and `abs(a - b) op literal`; `gwas`
  adds `--min-call-rate` and `--max-call-rate-difference`; `qc --group-by <col>` emits per-group
  summaries and exact two-sided Fisher differential-missingness `DIFF_MISS_P` (Bonferroni-corrected
  for `K >= 3` groups); `--exclude-bed` is available across `qc`, `stats`, `pca`, and `relatedness`
  (which also accepts `--min-af` and stored `.wreg` region names); `coverage` bigWig depth failures
  report sample names, paths, and `min`/`max`/`mean` summary statistics.

### Changed

- **CI & SQL test build optimization**: Unified `make test-sql` and `make test-release` feature
  resolution (eliminating duplicate DataFusion compilation) and set dev-profile `opt-level = 0` for
  DataFusion/sqlparser crates, cutting cold `make test-sql` time by `3.06x` (`386s -> 126s`) and
  giving the CI `sql` job a 45-minute timeout.

## [0.6.0] - 2026-12-30

### Added

- Native `tralala` tandem-repeat ingest and `WTRG\x02` binary format (`docs/spec/wtr-v2.md`) with
  typed `REPCN`, `REPCI`, `AP`, `METH`/`AM`, `GQ`, call flags, `<VNTRMUT>` attachment via
  `VMUT_TRID`, per-chunk AEAD encryption, `O(1)` locus directory lookup, `WTRG\x01` read
  compatibility, batched `tr ingest --input-list`, and CI-aware `warptile tr trios`.
- Indexed per-person methylation format `WMTH\x02` (`docs/spec/wmeth-v2.md`) with `64 kb` block
  index, exact `(n, k)` SoA encoding (`<= 1.5 B/site`), per-block subject-key AEAD encryption,
  `WMTH\x01` read fallback, batched `meth ingest --input-list`, 11-column `bedMethyl` export
  (`meth query --format bedmethyl`), and `warptile meth assoc` (FWL OLS with HC3 robust SEs,
  `lambda_gc`, and `.wtl` CpG-SNP masking).
- Read-only `warptile sql` tables `repeats`, `methylation`, and `methylation_sites` with keyring
  wiring for encrypted stores, bounded predicate enforcement, and GDPR live-subject filtering.
- Multi-omic `warptile diagnose` unscored `findings` section: proband non-benign `.wtr` calls with
  cis `AM`/`METH`, GRCh38 germline ICR methylation checks (catching unphaseable isodisomy),
  cross-modality `second_hit` flagging, and full UPD segment coordinates in JSON.
- GA4GH `seqcol` RFC-8785 Level-1 reference metadata persisted on `--reference` ingest, surfaced in
  `warptile inspect` (alias `info`), and verified on `warptile serve --reference` with NCBI `chrY`
  PAR-masking warnings.
- GA4GH VRS 2.0 SV export: `--precise-symbolic` (`<DEL>` -> `ga4gh:VA.*`) and `--format vrs-jsonl`
  paired breakend `Adjacency` (`ga4gh:AJ.*`) with canonical inversion endpoint ordering.
- Tier 0 golden micro-fixtures (`< 4 KB`) and checksummed real-data Tier 1 streaming script
  (`scripts/gcp/run_tiers_a_to_d.sh`).

### Changed

- `warptile ingest` now rejects multi-sample `.gbz` graphs explicitly rather than collapsing all
  walks into a single subject with `AN = 0`.
- `warptile meth` removes `meth/` from eager `gs://` `SHARED_DIRS` syncing while accepting and
  skipping legacy v0.5.1 `HEAD` entries on read.

### Fixed

- `SV × SNV` compound-het and gene-test rules: `1/*` calls under spanning deletions are preserved
  as biallelic, `1/1` under het `<DEL>` reports cleanly as trans, `0/1` inside het `<DEL>` flags a
  contradiction, duplicate same-type SVs (`>= 80%` reciprocal overlap) deduplicate without merging
  trans pairs, `in_bed` uses `symbolic_span()`, `transcript_amplification` is classified as
  `Structural` rather than LoF, and `Change::of` handles symbolic alleles.
- `diagnose` evaluates structural variants under `VariantClass::StructuralVariant` precedence and
  reads both plaintext and encrypted `WTRG\x02` / `WMTH\x02` sidecars.
- `.wmeth` ingest rejects non-CpG contexts (`CHH`/`CHG`), collapses `-`-strand CpGs onto canonical
  `+` coordinates, separates `combined` from `unassigned` tracks, and writes a fail-closed
  `c0.wmeth` v2 sentinel before ingest so legacy binaries cannot silently skip GDPR erasure.
- Beacon v2 returns HTTP `400` for symbolic and structural `variantType` queries instead of false
  negative `exists: false`, while preserving linear `variantType=SNP` queries.
- `Makefile` passes `--no-tests=pass` to `cargo nextest run` and includes `tr_tralala_tests` and
  `meth_v2_tests` in `test-sql`.

## [0.5.1] - 2026-12-29

### Changed

- Pure-Rust Roaring bitmaps perform `and`, `or`, `andnot`, and `xor` in place with `(Bitmap, Array)`
  fast paths and `65_536`-aligned key-shift offsets; tile cover extraction coalesces sub-block
  ranges directly (#79).
- `gene-test` hoists Householder scratch buffers, reuses `share == 0.0` SKAT-O kernels when
  unscaled, shares identical mask member sets across masks/`--max-af`, parallelizes `(gene, trait)`
  scoring in deterministic order, and skips contig-wide phase decodes for empty subject sets (#79).
- `pca --alleles` filters the requested allele list before scanning the store; `qc --bed` and
  `stats` stream windows with length-aware 64 kb boundary admission, unified allele-span matching
  (including symbolic `<DEL>` and `relatedness --bed`), `O(log n)` window lookup, and chunked
  running `WindowAcc` folds (#81).
- `clinical-dual` read-depth filters (`dp`/`ad`/`ab`) decouple settled rows from open rows so
  already-decided alleles do not trigger redundant capsule flushes and decrypts (#80).
- CI rotates cache keys (`v2-*`, `cache-on-failure: false`), splits `warptile-sql` into a dedicated
  shard, builds lean CLI/parity shards (`--no-default-features --features mimalloc`), and adds a
  `warptile-py` wheel and PyArrow round-trip check; documented the lean build in
  `docs/getting-started.md` (#77, #78).

### Fixed

- `locus-gt` import normalizes missing quality fields consistently across both fast-path and
  fallback record parsers (including `dp`, `alt_depth`, witnesses, and no-call blocks), and catalog
  manifest loading retries cleanly on strictly newer snapshots (#77).
- `.bed.gz` inputs now work uniformly across `relatedness --bed`, `sex-check --bed`,
  `--assume-hom-ref-bed`, `gene-test --mask-bed`, and `--regions` (#78).
- `gene-test --prior-power 0` assigns uniform weights (`Q_WBH == Q_BH`), temporary spool files
  handle bare filenames and `-`/`/dev`/`/proc` outputs safely, and `--exclude-from-gene-p`
  validates mask names upfront when `--set-list`/`--mask-def` are absent (#78).
- `homref_issue70_tests` gates its `warptile sql` assertion behind `#[cfg(feature = "sql")]`.

## [0.5.0] - 2026-12-29

### Added

- `warptile stats` for filtered variant counts and `warptile qc` for sample, site, and trio QC (#28).
- `warptile sql` for read-only Apache DataFusion SQL queries (#31).
- `warptile migrate --to-v9`, which lets commands load only the catalog parts they need, and
  `--rollback-to-flat` to undo it (#29).
- REGENIE step 1 with bounded memory (`--loco-memory`) and reusable predictions
  (`--save-loco`, `--load-loco`) (#25).
- PCA projection with shrinkage correction (`pca --project --oadp`) and sparse LD matrix export
  (`ld --export-matrix`) (#28).
- `relatedness` and `pca` accept `--where`; `relatedness` also accepts `--bed` and `--alleles` (#72).
- `--max-p` works with `gwas --survival-time` and `--interaction` (#73).
- Import of VG `.gbz` graphs and of assemblies as `PAF` and `FASTA` (#33).
- `annotate --gene-table` and `annotate --merge`, plus `gene-test --gene-priors` (weighted
  Benjamini-Hochberg FDR) and `--genes @FILE` (#75).
- `gene-test` options `--collapse-copies`, `--control-mask`, `--exclude-from-gene-p`,
  `--include-bed`, and `--exclude-bed` (#76).
- `--assume-hom-ref` and `--assume-hom-ref-bed` for stores without reference blocks, and a warning
  when a store has none (#70).
- Haplotype-based compression (`WSYL`) in `.wtl` tiles (#22) and persistent haplotype graphs (#6).
- `scripts/export_bundle.py`, which writes `results-bundle/v1` files.
- Community and governance files (`LICENSE`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `SECURITY.md`,
  `CITATION.cff`, `CHANGELOG.md`, and `.github/` templates).

### Changed

- **`gene-test` and `meta-gene` now default to `--collapse-copies 1` instead of `10`** (#76). Pass
  `--collapse-copies 10` for the previous behavior.
- `gene-test --genes` warns about unknown symbols and fails only if none is found (#73).
- `relatedness` uses only autosomes unless `--all-contigs` is given (#72).
- `PGEN` and `BGEN` files are streamed during import, and the 64M-cell `PGEN` limit is removed (#23).
- Default imports write smaller capsules and parse text faster (#50); `locus-bcf` bulk imports use
  less memory (#69).
- Filters on read depth (`dp`/`ad`/`ab`) no longer re-read the same capsules once per chromosome (#74).
- The bitmap implementation is now written in Rust, removing the C/C++ CRoaring dependency (#21).
- The project is now released under the MIT License.

### Fixed

- `gwas --survival-time` and `--interaction` ignored `--where` in windows without matching variants (#73).
- `ld --clump` failed on `.tsv.gz` inputs (#73).
- `gene-test`: phase in recessive tests, missing genotypes, carrier counts, STAAR-O weights,
  noncoding `--mask-bed` fallback, and the switch from SPA to Firth (#71).
- `relatedness` and `sex-check` on merged exome cohorts padded with `0/0` calls (#72).
- `sex-check` recognizes males from haploid non-PAR `chrX` calls without depth or `chrY` data, and
  skips unneeded callset opens on locus-only stores (#67).
- `--loco` on exome cohorts selected far fewer step-1 sites than `--loco-sites` allowed (#67).
- `gwas --survival-time` uses less CPU time and bounded cache memory (#67).
- `annotate`: `CSQ` values with trailing commas, VCF `Number=` metadata, sites-only numeric
  annotation VCFs, `.vep_seen` incremental tracking, and `VCF_QUAL`/`VCF_FILTER` fields (#68).
- `locus-bcf` import: fast-path decoding, missing `GQ` handling, and header/format edge cases (#69).
- Run records no longer contain paths of export indexes, backups, summaries, or loadings.

### Internal

- Extracted analytics into the `warptile-analytics` crate, split oversized modules to stay within
  the 649-line limit, and switched CI test runs to `cargo-nextest`.

## [0.4.0] - 2026-12-29

### Added

- S3, MinIO, R2, ADLS, and HTTP store URIs, an encrypted local NVMe cache, 2-RTT hoisted cloud
  reads, Crypt4GH (`.c4gh`), KMS-wrapped per-stripe keyrings, DUO access control, and crash-safe
  shard staging (#30).
- `warptile serve --beacon-v2`, a GA4GH Beacon v2 server with RefSeq GRCh38 VRS 2.0 digests, DUO
  token authentication, and small-count suppression.
- V9 catalog format with a two-level manifest directory, encrypted sample metadata, and incremental
  summaries (#29).
- Native Tabix (`.tbi`) and CSI (`.csi`, `> 512 Mb`) export indexing, remote HTTP/`gs://` region
  slicing, and FASTA-backed indel left-alignment (Tan et al. 2015) (#34).
- Somatic analysis for tumor-normal and ctDNA data: panel of normals, orientation-bias filters, TMB,
  copy number, LOH, and COSMIC v3.4 SBS96 signatures (#35).
- Pangenome graphs: HPRC GFA v1.1 W/P-line snarl decomposition, binary `.wgbz` graphs, SV-QTL, and
  phased haplotype graph support (#6, #33).
- Cluster filesystem lock tests (CephFS, Lustre, BeeGFS, NFSv4), 2-node SLURM lock stress harness,
  incremental VEP per-gene refresh, and release-mode CI checks (#42, #51).

## [0.3.0] - 2026-12-29

### Added

- Faster bitmap and rare-variant decoding (#21), and a prototype of `WSYL` haplotype compression (#22).
- Saddlepoint logistic tests, sparse mixed models, 2-df genotypic, GxE, and survival GWAS, STAAR-O
  with BED masks, mixed-model gene-test calibration, and federated `meta-gene` (#26, #27, #48).
- Streaming Parquet and Arrow IPC export, Python bindings (`warptile-py`) sharing Arrow data without
  copying, `BGEN v1.2` and `PGEN` import, per-chromosome/stdin/`--region` import, and dosage-orphan
  checks (#24, #31, #40).
- Tandem repeat queries (`TRGT`/`ExpansionHunter`/`GangSTR`), haplotype-resolved `bedMethyl`
  methylation, `warptile diagnose` (Phenopacket/HPO Resnik scoring and phased compound-het), ROH
  `F_ROH` and LD weighting, and GRCh37/exome/array hierarchical ancestry (#33, #43, #45, #46).
- Lower memory use, fewer FASTA reads, and encrypted temporary spools for multi-wave `--input-list`
  imports (#60–#65).

## [0.2.0] - 2026-12-28

### Added

- Safer locking on network filesystems (atomic write leases with heartbeat, lock-free read-only
  keyring, NFSv4 negative-dentry fix), GDPR header scrubbing, and encrypted bucket copies of
  coverage and dosages on `gs://` (#38, #39, #51, #52).
- Reference-block coalescing for gVCFs and parallel `--input-list` cohort imports with 64-capsule
  `.blob` packs (#56, #57, #59).
- Parallel PCA eigensolver, contig-parallel LD pruning, intra-window GWAS threading, parallel 5-fold
  LOCO ridge, wave-parallel dual-axis ingest, and pipelined `PGEN`/`BCF` export.

### Fixed

These fixes address #20, #53, #54, #55, and #58.

- Shared site metadata encoding for `clinical-dual` import and float-declared `FORMAT` coercion in
  BCF export.
- Multi-allelic `PL >= 362` overflow, `PGEN` tail-bit handling, and symbolic/breakend `ALT` parsing.
- LOCO quantitative-trait scale restoration, multiallelic ROH heterozygote preservation, gene-test
  `*` and `Beta(<1)` `NaN` handling, and SBAT collinear exclusion.
- Cgroup page-cache accounting and all-`./.` `CombineGVCFs` guard with `--allow-empty-genotypes`.

[Unreleased]: https://github.com/berntpopp/warptile/compare/v0.7.0...HEAD
[0.7.0]: https://github.com/berntpopp/warptile/compare/v0.6.2...v0.7.0
[0.6.2]: https://github.com/berntpopp/warptile/compare/v0.6.1...v0.6.2
[0.6.1]: https://github.com/berntpopp/warptile/compare/v0.6.0...v0.6.1
[0.6.0]: https://github.com/berntpopp/warptile/compare/v0.5.1...v0.6.0
[0.5.1]: https://github.com/berntpopp/warptile/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/berntpopp/warptile/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/berntpopp/warptile/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/berntpopp/warptile/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/berntpopp/warptile/releases/tag/v0.2.0
