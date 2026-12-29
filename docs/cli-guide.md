# CLI, Filtering, Annotation, Export & Operations

Reference guide for day-to-day Warptile querying, filtering, cohort summaries, QC, DataFusion SQL,
annotation, metadata management, export, GDPR erasure, maintenance, and Beacon v2 serving.

## Subcommand Overview

| Category | Subcommands |
| --- | --- |
| **Store lifecycle** | `init`, `ingest`, `replace`, `delete`, `callsets`, `compact`, `cleanup`, `inspect`, `migrate` |
| **Metadata & tracks** | `samples`, `coverage`, `regions`, `fields`, `annotate` |
| **Query, QC & SQL** | `query`, `an`, `stats`, `qc`, `sql`, `export`, `serve` |
| **Association & PRS** | `gwas`, `gene-test`, `meta-gene`, `prs` |
| **Population & QC analytics** | `relatedness`, `ld`, `pca`, `ancestry`, `sex-check`, `roh` |
| **Clinical & specialty** | `compound-het`, `de-novo`, `upd`, `heteroplasmy`, `diagnose`, `tr`, `meth`, `pon`, `somatic`, `gbz` |
| **Benchmarking** | `bench` |

Every command accepts `-v`/`-vv` verbosity and `--run-record FILE` (`RO-Crate` Process Run Crate
0.5 recording software version, all flags/defaults, status, and input/output SHA-256 digests without
leaking directory paths or host/user names).

## Unified Filtering (`--where`, BED Intervals & `--assume-hom-ref`)

One filter expression language works across `query`, `export`, `gwas`, `gene-test`, `compound-het`,
`de-novo`, `qc`, `ld`, `pca`, `relatedness`, `roh`, `sex-check`, `upd`, and `heteroplasmy`
([full grammar](spec/filter-language.md)).

```bash
warptile query --store "$STORE" \
  --where 'impact >= MODERATE and rare(gnomADe_AF, 0.001) and none(controls, hom)' --out hits.tsv
warptile query --store "$STORE" \
  --where 'any("CHILD", het and dp >= 10 and 0.25 <= ab <= 0.75) and none(parents, ad >= 2)' \
  --group 'parents=family == 7 and role == parent' --out trio_hits.tsv
warptile export --store "$STORE" --format vcf --where 'gene == PKD1 and af < 0.01' --output pkd1.vcf.gz
```

- **Available fields**: Allele metrics (`pos`, `type`, `af`, `carriers`, `hwe`), annotation fields
  (`gene`, `impact`, `effect`, `lof`, plus all imported `--fields` and `--text-fields`), group
  statistics (`af(G)`, `hwe(G)`, `callrate(G)`), region predicates (`in_bed(NAME)` or
  `in_bed(@FILE)`), and sample/group quantifiers (`any`, `all`, `none`, `count`, `frac` over
  `carrier`, `het`, `hom`, `called`, `gq`, `depth`, `dp`, `ad`, `ab`).
- **Profile & read-level behavior**: `dp`, `ad`, and `ab` require `clinical-dual` or
  `biobank-dual` (`biobank-dual` clamps depths `> 254` to `255+`). `none(parents, ad >= 2)` also
  drops sites where a `0/0` parent has alternate witness reads.
- **Groups, definitions & missing values**: Use tags/saved groups from `warptile samples`, inline
  `--group NAME=EXPR`, `--define NAME=EXPR`, and `--definitions FILE`. Multi-gene alleles are
  evaluated independently per gene. Missing values are neither true nor false (counted as `unknown`;
  use `missing(x)` or `rare(x, LIMIT)`). Misspelled identifiers fail fast.
- **BED interval filters**: On `gwas` and `gene-test`, repeatable `--include-bed BED` (OR-combined)
  and `--exclude-bed BED` (AND-NOT) compose cleanly with `--where`, `--mask`, `--rare-in`, and
  `--genes`—ideal for masking low-mappability regions like `PKD1` exons 1–33.
- **Variant-only stores (`--assume-hom-ref`)**: On `query`, `an`, `gwas`, `gene-test`, `pca`,
  `relatedness`, and `sex-check`, opt in to `--assume-hom-ref` (or `--assume-hom-ref-bed BED`) to
  treat absent `Band0Uncallable` sites as `0/0` on stores with zero reference blocks (matching
  `bcftools merge -0`).

## Querying, `an`, `stats` & Single-Pass `qc`

### `query` & `an`

Coordinates passed to `--pos`, `--start`, and `--end` (on `query`, `an`, and `annotate`) are
**0-based** (`[start, end)` half-open), whereas `--regions` (`export`, `ingest`, `stats`, `qc`,
`pca`) uses **1-based inclusive** coordinates (`chr:start-end`, as in `bcftools -r`).

- `warptile an --store "$STORE" --contig chr1 --pos 100` computes exact Three-Factor `AC`,
  `AN_NON_STAR`, `STAR_AC`, and cross-technology concordance (`--min-gq 0|20|30`; pass `--min-gq 20`
  on gVCF inputs where callers emit `0/0` with `GQ=0` at uncovered sites).
- `warptile query` supports `--mode carriers` (default without `--where`), `witnesses` (`0/0`
  sub-threshold alt reads), `consequence` (`--consequence structural`, etc.), and `summary`
  (default with `--where`; `--annotation NAME` appends annotation columns; `--out FILE` writes TSV).

### Filtered Variant Summaries (`warptile stats`)

Ultra-fast filtered counts per cohort, contig, sample group, consequence, and sample (`bcftools
stats` PSC parity):

```bash
warptile stats --store "$STORE" --regions chr1:1-50000000 --consequence lof,missense \
  --max-af 0.01 --pass-only --group-by ancestry --by-contig --by-sample --format tsv --out stats.tsv
```

Supports `--regions`, `--bed BED|NAME`, `--genes`, `--set-list`, `--samples`, `--group`,
`--group-by COLUMN|groups`, `--consequence`, `--annotation`, `--class snv|indel|mnv|sv`,
`--min-af`/`--max-af`, `--min-ac`/`--max-ac`, `--min-an`, `--min-dp`, `--min-gq`,
`--zygosity het|hom-alt|carrier|hom-ref`, `--pass-only`, `--singleton`/`--doubleton`,
`--private-to GROUP`, `--by-contig`, `--by-sample`, `--by-consequence`, and `--format tsv|json`.

### Single-Pass Cohort QC (`warptile qc`)

Computes sample call rate, missingness, `Ti/Tv`, `Het/Hom`, inbreeding `F`, sex-check summary,
inline `F_ROH`, KING-robust kinship, OADP ancestry summary, per-site `GENO`/HWE, and trio Mendelian
errors in one streaming pass:

```bash
warptile qc --store "$STORE" --pedigree cohort.fam --ancestry-reference 1kg_ref.wpc \
  --out sample_qc.tsv --site-out site_qc.tsv --trio-out trio_qc.tsv
```

Key options: `--format tsv|json`, `--samples`, `--where`, `--regions`, `--bed`, `--all-contigs`
(default restricts autosomal metrics to `1..=22`), `--kinship true|false`, `--kinship-threshold`
(default `0.0884`), `--roh-min-kb` (`500`), `--roh-min-sites` (`20`), `--roh-max-gap-kb` (`1000`),
and `--min-gq`.

## SQL Queries (`warptile sql`)

Execute read-only Apache `DataFusion` SQL against four logical tables (`variants`, `annotations`,
`subjects`, `genotypes`). Window/region filters prune `.wtl` tiles and consequence filters push down
into `.wtl.ann` bitmaps (`0` tile decodes on pruned windows); DDL/DML/`COPY`/`SET` are disabled.

> **Important (`annotations` table source)**: SQL `annotations` and `variants.consequence` read
> catalog `.wtl.ann` consequence bitmaps populated by `warptile annotate --consequence ...`,
> **not** `.wann` VEP/SnpEff layers from `annotate --vep` / `--input` (nor local sidecars from
> `diagnose --index-scores`). Filtering on `consequence` in SQL returns 0 rows unless `.wtl.ann`
> tags have been attached via `warptile annotate --consequence`.

```bash
warptile sql --store "$STORE" --format parquet --out chr1_lof.parquet \
  "SELECT v.contig, v.pos_1based, v.ref, v.alt, v.ac, v.an_non_star, v.af, a.consequence \
   FROM variants v JOIN annotations a ON v.allele_uid = a.allele_uid \
   WHERE v.contig = 'chr1' AND a.consequence = 'loss_of_function'"
```

Key table columns:
- `variants`: `contig`, `pos_0based`, `pos_1based`, `ref`, `alt`, `allele_uid`, `ac`,
  `an_non_star`, `an_total`, `star_ac`, `af`, `carrier_subjects`, `hom_alt_subjects`,
  `callable_subjects`, `consequence`.
- `annotations`: `contig`, `pos_0based`, `pos_1based`, `allele_uid`, `consequence`.
- `subjects`: `subject_id`, `stripe_id`, `sample_name`, `karyotype`.
- `genotypes`: `contig`, `pos_0based`, `pos_1based`, `allele_uid`, `subject_id`, `stripe_id`,
  `dosage`, `hom_alt`, `modality`.

Supported `--format` values: `tsv` (default), `json`, `parquet`, `arrow-ipc`.

## Annotation (`warptile annotate`)

Annotations are stored in lightweight `.wann` layers ([spec](spec/wann-layer-v1.md)) without
rewriting genotypes; multiple named layers (`--name`) can coexist.

```bash
# Run Ensembl VEP or vep-rs directly (incremental via .vep_seen; pass --full-refresh to rebuild)
warptile annotate --store "$STORE" --vep vep --fields gnomADe_AF \
  --transcripts-with CANONICAL -- --cache --offline --af_gnomade

# Import VEP (VCF/JSON/tab/vep-rs Parquet), SnpEff (ANN), or TSV (CHROM POS REF ALT ...)
# (fields such as CADD_PHRED or LOF=HC require the corresponding VEP plugins; missing fields error)
warptile annotate --store "$STORE" --input sites.vep.vcf.gz --fields gnomADe_AF,CADD_PHRED \
  --text-fields CLIN_SIG,HGVSp

# Add new variant scores without overwriting existing transcripts/consequences
warptile annotate --store "$STORE" --input clinvar.vcf.gz --merge --text-fields CLNSIG

# Join a gene-level table in place (auto-detects SYMBOL/GENE/HGNC_SYMBOL/GENE_ID/ENSEMBL_GENE_ID)
warptile annotate --store "$STORE" --gene-table gnomad_constraint.tsv.gz --fields LOEUF,pLI

# Re-import after adding samples (verified by SHA-256)
warptile annotate --store "$STORE" --refresh
```

- **Per-gene isolation**: Effects and scores are tracked per `(allele, gene)`, so a LoF call in one
  gene never contaminates an overlapping neighbor. `--transcripts-with MANE_SELECT` or `CANONICAL`
  filters transcripts before aggregation.
- **Aggregation & missingness**: Conflicting transcript values take the maximum by default (minimum
  for scores like `SIFT`/`LOEUF`, nearest-to-zero for `DISTANCE`; override with `FIELD:min`,
  `FIELD:max`, `FIELD:abs`). Missing scores stay `NA` and are never coerced to `0`.
- **Canonical 9-class tags**: Attach classes directly with `--contig`, `--pos` (or `--allele`), and
  `--consequence missense,loss-of-function,synonymous,splice,intronic,intergenic,regulatory,structural,repeat-expansion`.

## Samples, Regions, Coverage & Fields

- **Sample table (`warptile samples`)**: Manage attributes, tags (fixed lists), and saved groups
  (live filter expressions). The sample table ([spec](spec/sample-table-v2.md)) is **not
  encrypted**—never encode clinical diagnoses in tag names; subject rows are erased on shred.
  ```bash
  warptile samples --store "$STORE" --input samples.tsv
  warptile samples --store "$STORE" --add-tag ukb --set batch=7 --samples @ids.txt
  warptile samples --store "$STORE" --save-group 'eur_cases=ancestry == EUR and status == 2'
  warptile samples --store "$STORE" --add-tag freeze1 --samples 'eur_cases and ukb'
  ```
- **Region sets (`warptile regions`) & schema discovery (`warptile fields`)**:
  ```bash
  warptile regions --store "$STORE" --add targets=exome_targets.bed.gz
  warptile fields --store "$STORE" --stats
  ```
- **Coverage & capture kits (`warptile coverage`)**: Optional banded depth tracks (`mosdepth`
  `per-base`/`quantized`, `bedGraph`, `bigWig`, `d4tools view`; [spec](spec/wcov-layer-v1.md)) used
  when `--min-depth` is passed to analytics commands (genotypes below threshold become missing for
  carriers and non-carriers alike; never turns missing into `0/0`). `--list FILE` takes a
  headerless tab-separated table (`sample<TAB>path`, one line per sample; samples referencing the
  same path share one track).
  ```bash
  warptile coverage --store "$STORE" --list depth.tsv --levels 10,20 --out depth_summary.tsv
  warptile coverage --store "$STORE" --list kits.tsv --targets
  ```

## Exporting Data (`warptile export`)

```bash
warptile export --store "$STORE" --format vcf --callset-id 3 --output single.vcf.gz
warptile export --store "$STORE" --format vcf --sites-only --regions chr1:1-100000 --output -
warptile export --store "$STORE" --format bcf --samples 'ukb and age >= 60' --output cohort.bcf
warptile export --store "$STORE" --format pgen --output-prefix cohort_plink
warptile export --store "$STORE" --format vcz --bitround 8 --output cohort.vcz
warptile export --store "$STORE" --format parquet --where 'impact >= HIGH' --output lof.parquet
warptile export --store "$STORE" --format arrow-ipc --output cohort.arrow
warptile export --store "$STORE" --format vrs --reference GRCh38.fa.gz --output alleles.vrs.tsv
```

- **Formats**: `vcf`, `bcf`, `pgen` (`.pgen`/`.pvar`/`.psam`), `vcz` (VCF Zarr v2), `parquet`,
  `arrow-ipc`, `arrow-json` (supports `--consequence` and `--fields` projection), and `vrs` (GA4GH
  VRS 2.0). Passing `--output -` streams `vcf`, `bcf`, `arrow-json`, `parquet`, `arrow-ipc`, or
  `vrs` to stdout (JSON status goes to stderr).
- **Indexes**: `.vcf.gz` automatically writes `.tbi` (`.csi` beyond `512 Mb`) and `.bcf` writes
  `.csi`; control explicitly with `--write-index auto|tbi|csi|none` or `--no-index`. Output files
  are atomically replaced only on success.
- **Genotype semantics**: Cohort `vcf`/`bcf` write `GT` (and carrier `GQ`, no `DP`) over selected
  `--samples`. Phase (`|` vs `/`) and allele order are preserved in `vcf`/`bcf`/`vcz` (and het
  calls in `pgen`); phase sets (`PS`/`PGT`/`PID`) reside in capsules and appear in `--callset-id`
  exports. Half-calls (`./1`) stay intact in `vcf`/`bcf`/`vcz` and become missing in `pgen`.
  `FILTER` is `PASS` if any carrier passed, `WARP_NONPASS` if none did, and `.` without carriers.

## GDPR Erasure, Compaction, Cleanup & Beacon v2

- **Subject erasure (`warptile delete --shred-subject ID`)**: Destroys the subject's DEK, capsules,
  genotypes, sample name, coverage/TR/methylation tracks, all callset versions, and private-allele
  annotations/listings. If interrupted, reads fail closed until a writing command (such as
  `warptile compact`) completes the scrub (if an *older* Warptile release was interrupted during a
  shred, private alleles may remain in allele lists—re-ingest the store without the erased subject).
  *External artifacts*: Delete any previously exported `.wloc` files (from `--save-loco`), summary
  tables, or backups that may still reflect the erased subject.
  *Multi-sample capsule note*: Without `--bulk-load`, lossless capsules of *other* people ingested
  from the same multi-sample VCF retain source record lines (`ALT`/`INFO`, never the erased
  subject's genotype or name). With `--bulk-load`, non-carrier sites live in a shared site list
  from which private alleles are scrubbed directly.
- **Compaction & GC**: `warptile compact --store "$STORE" [--stripe N] [--force]` compacts stripes
  with `>= 5%` tombstones (or restores region-summary speed after deletes/replaces).
  `warptile cleanup --store "$STORE" [--dry-run]` removes outdated immutable objects (retaining
  objects active within the last 24 hours on `gs://`; [spec](spec/cleanup-v1.md)).
- **Stateless GA4GH Beacon v2 (`warptile serve`)**:
  ```bash
  warptile serve --store "$STORE" --beacon-v2 --bind 127.0.0.1:8080 \
    --granularity aggregated --min-count 5 --reference GRCh38.fa.gz \
    --duo-registry consent.wcon --duo-tokens tokens.json
  ```
  Strictly non-individual-level (`boolean`, `count`, or `aggregated` with `k`-anonymity floor
  `--min-count` on both carriers and non-carriers), fail-closed DUO RBAC, and optional local NVMe
  read cache (`--disk-cache-dir`, `--disk-cache-max-bytes`) for remote cloud stores.
