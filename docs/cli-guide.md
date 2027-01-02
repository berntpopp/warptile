# CLI, Filtering, Annotation, Export, and Operations

## Subcommand overview

| Category | Subcommands |
| --- | --- |
| **Store lifecycle** | `init`, `ingest`, `replace`, `delete`, `callsets`, `compact`, `cleanup`, `inspect`, `migrate` |
| **Metadata and tracks** | `samples`, `coverage`, `regions`, `fields`, `annotate` |
| **Query, QC, and SQL** | `query`, `an`, `stats`, `qc`, `sql`, `export`, `serve` |
| **Association and PRS** | `gwas`, `gene-test`, `meta-gene`, `prs` |
| **Population and QC analytics** | `relatedness`, `ld`, `pca`, `ancestry`, `sex-check`, `roh` |
| **Clinical and specialty** | `compound-het`, `de-novo`, `upd`, `heteroplasmy`, `diagnose`, `tr`, `meth`, `pon`, `somatic`, `gbz` |
| **Benchmarking** | `bench` |

Every command accepts `-v`/`-vv` and `--run-record FILE`
([details](getting-started.md#build-from-source)). Run records leave out directory paths, host
names, and user names.

## Filtering (`--where`, BED intervals, and `--assume-hom-ref`)

One filter language works across `query`, `export`, `gwas`, `gene-test`, `compound-het`, `de-novo`,
`qc`, `ld`, `pca`, `relatedness`, `roh`, `sex-check`, `upd`, and `heteroplasmy`
([full grammar](spec/filter-language.md)).

```bash
warptile query --store "$STORE" \
  --where 'impact >= MODERATE and rare(gnomADe_AF, 0.001) and none(controls, hom)' --out hits.tsv
warptile query --store "$STORE" \
  --where 'any("CHILD", het and dp >= 10 and 0.25 <= ab <= 0.75) and none(parents, ad >= 2)' \
  --group 'parents=family == 7 and role == parent' --out trio_hits.tsv
warptile export --store "$STORE" --format vcf --where 'gene == PKD1 and af < 0.01' --output pkd1.vcf.gz
```

| Category | Fields and predicates |
| --- | --- |
| Allele | `pos`, `type`, `af`, `carriers`, `hwe` |
| Annotation | `gene`, `impact`, `effect`, `lof`, plus all imported `--fields` and `--text-fields` |
| Group and region | `af(G)`, `hwe(G)`, `callrate(G)`, `in_bed(NAME)`, `in_bed(@FILE)` |
| Sample quantifiers | `any`, `all`, `none`, `count`, `frac` over `carrier`, `het`, `hom`, `called`, `gq`, `depth`, `dp`, `ad`, `ab` |

Read-level fields (`dp`, `ad`, `ab`) require `clinical-dual` or `biobank-dual` (`biobank-dual`
clamps depths `> 254` to `255+`). `none(parents, ad >= 2)` also drops sites where a `0/0` parent
has alternate witness reads.

Filters can reference tags and saved groups from `warptile samples`, inline `--group NAME=EXPR`,
`--define NAME=EXPR`, and `--definitions FILE`. Multi-gene alleles are evaluated separately per
gene. Missing values are neither true nor false (`unknown`; use `missing(x)` or `rare(x, LIMIT)`).
Unknown names are an error.

On `gwas` and `gene-test`, repeatable `--include-bed BED` (OR-combined) and `--exclude-bed BED`
(AND-NOT) can be combined with `--where`, `--mask`, `--rare-in`, and `--genes`. Use them to exclude
regions with poor mappability, such as `PKD1` exons 1–33.

On `query`, `an`, `gwas`, `gene-test`, `pca`, `relatedness`, and `sex-check`, `--assume-hom-ref`
treats sites missing from a variant-only store (zero reference blocks) as `0/0`, like
`bcftools merge -0`. `--assume-hom-ref-bed BED` limits this behavior to target regions.

## Querying, `an`, `stats`, and `qc`

### Coordinate conventions

| Flags | Convention | Commands |
| --- | --- | --- |
| `--pos`, `--start`, `--end` | 0-based (`[start, end)` half-open) | `query`, `an`, `annotate` |
| `--regions chr:start-end` | 1-based inclusive (as in `bcftools -r`) | `export`, `ingest`, `stats`, `qc`, `pca` |

`query --mode summary --start --end` lists the alleles whose `POS` is in the range, so that adjacent ranges count none
twice. `--regions` takes all that overlap it, like `bcftools view -r`, also a `<DEL>` that starts before. For a summary
of these, leave out `--start` and `--end` and give a BED file: `--where 'in_bed(@region.bed)'`.

Note that `gene-test --regions` takes a BED file path rather than a `chr:start-end` string.

### `query` and `an`

- `warptile an --store "$STORE" --contig chr1 --pos 100` reports `AC`, `AN_NON_STAR`, `STAR_AC`,
  and agreement between assays (`--min-gq 0|20|30`; see
  [gVCF hom-ref quality](analytics-guide.md#gvcf-hom-ref-quality) when callers emit `0/0` with
  `GQ=0`).
- `warptile query` supports `--mode carriers` (default without `--where`), `witnesses` (`0/0` calls
  with alternate reads), `consequence` (`--consequence structural`, etc.), and `summary` (default
  with `--where`; `--annotation NAME` appends annotation columns; `--out FILE` writes TSV).

### Filtered variant counts (`warptile stats`)

Counts variants by cohort, contig, sample group, consequence, or sample. Per-sample `N_MISSING`,
`N_TS` and `N_TV` match the `PSC` lines of `bcftools stats`. The others count each `ALT` allele by itself
and differ by definition:

- `N_HOM_REF`, `N_HET`, `N_HOM_ALT` and `HET_HOM` cover all alleles. In `PSC`, het and hom-alt calls
  are only those of SNVs.
- `N_INDEL` leaves out changes of 50 bases or more, which are in `N_SV`.
- `N_SINGLETONS` counts alleles with `AC = 1`, `PSC` records with one non-reference person, who can
  be homozygous.

```bash
warptile stats --store "$STORE" --regions chr1:1-50000000 --consequence lof,missense \
  --max-af 0.01 --pass-only --group-by ancestry --by-contig --by-sample --format tsv --out stats.tsv
```

- **Regions and genes**: `--regions`, `--bed BED|NAME`, `--genes`, `--set-list`
- **Samples and groups**: `--samples`, `--group`, `--group-by COLUMN|groups`, `--private-to GROUP`
- **Variant class and frequency**: `--consequence`, `--annotation`, `--class snv|indel|mnv|sv`,
  `--min-af`/`--max-af`, `--min-ac`/`--max-ac`, `--min-an`, `--singleton`/`--doubleton`
- **Call quality and zygosity**: `--min-dp`, `--min-gq`, `--pass-only`,
  `--zygosity het|hom-alt|carrier|hom-ref`
- **Output breakdown**: `--by-contig`, `--by-sample`, `--by-consequence`, `--format tsv|json`

### Cohort QC (`warptile qc`)

Computes call rate, missingness, `Ti/Tv`, `Het/Hom`, inbreeding `F`, sex, runs of homozygosity
(`F_ROH`), KING-robust kinship, and ancestry (with projection-shrinkage correction) per sample, plus
missingness and HWE per site and Mendelian errors per trio.

```bash
warptile qc --store "$STORE" --pedigree cohort.fam --ancestry-reference 1kg_ref.wpc \
  --out sample_qc.tsv --site-out site_qc.tsv --trio-out trio_qc.tsv
```

Key options: `--format tsv|json`, `--samples`, `--where`, `--regions`, `--bed`, `--all-contigs`
(default restricts autosomal metrics to `1..=22`), `--kinship true|false`, `--kinship-threshold`
(default `0.0884`), `--roh-min-kb` (`500`), `--roh-min-sites` (`20`), `--roh-max-gap-kb` (`1000`),
and `--min-gq`.

## SQL queries (`warptile sql`)

Run read-only Apache DataFusion SQL on four tables (`variants`, `annotations`, `subjects`,
`genotypes`). Filters on position or consequence reduce the data read. Statements that modify data
or settings (DDL, DML, `COPY`, `SET`) are disabled.

A query holds at most half of the free memory. For plaintext stores, larger sorts and groupings continue
in temporary files in `$TMPDIR`, which only you can read. They are removed in the end, but stay if the
process is killed. **Encrypted stores never write them**, so that no decrypted genotypes reach the disk:
a query above the limit fails and names the limit. Select a smaller region, fewer people or fewer
columns, or leave out `ORDER BY`. Large joins can fail in the same way for every store.

All formats are written while the rows arrive, so a query that fails halfway has already written some to
standard output.

> **SQL does not see VEP or SnpEff annotations.** `annotations` and `variants.consequence` contain
> only classes added with `warptile annotate --consequence` (not `.wann` layers from `--vep` or
> `--input`, nor local score sidecars from `diagnose --index-scores`). Without those tags, a filter
> on `consequence` returns no rows.

```bash
warptile sql --store "$STORE" --format parquet --out chr1_lof.parquet \
  "SELECT v.contig, v.pos_1based, v.ref, v.alt, v.ac, v.an_non_star, v.af, a.consequence \
   FROM variants v JOIN annotations a ON v.allele_uid = a.allele_uid \
   WHERE v.contig = 'chr1' AND a.consequence = 'loss_of_function'"
```

Table columns:
- `variants`: `contig`, `pos_0based`, `pos_1based`, `ref`, `alt`, `allele_uid`, `ac`,
  `an_non_star`, `an_total`, `star_ac`, `af`, `carrier_subjects`, `hom_alt_subjects`,
  `callable_subjects`, `consequence`, `end_1based` (last base, also of symbolic alleles such as
  `<DEL>`; insertions of different lengths differ only in `allele_uid`, so join on that).
- `annotations`: `contig`, `pos_0based`, `pos_1based`, `allele_uid`, `consequence`.
- `subjects`: `subject_id`, `stripe_id`, `sample_name`, `karyotype`.
- `genotypes`: `contig`, `pos_0based`, `pos_1based`, `allele_uid`, `subject_id`, `stripe_id`,
  `dosage`, `hom_alt`, `modality`.

Supported `--format` values: `tsv` (default), `json`, `parquet`, `arrow-ipc`. In `tsv`, tabs, line breaks
and backslashes inside a value are written as `\t`, `\n`, `\r` and `\\`. In `json`, `rows` is the first key.

## Annotation (`warptile annotate`)

Annotations are stored in separate `.wann` files ([spec](spec/wann-layer-v1.md)), so genotypes are
not rewritten; multiple named layers (`--name`) can coexist.

```bash
# Run Ensembl VEP or vep-rs directly (incremental via .vep_seen; pass --full-refresh to rebuild)
warptile annotate --store "$STORE" --vep vep --fields gnomADe_AF \
  --transcripts-with CANONICAL -- --cache --offline --af_gnomade

# Import VEP (VCF/JSON/tab/vep-rs Parquet), SnpEff (ANN), or TSV (CHROM POS REF ALT ...)
# Fields such as CADD_PHRED or LOF=HC require the corresponding VEP plugins; missing fields error
warptile annotate --store "$STORE" --input sites.vep.vcf.gz --fields gnomADe_AF,CADD_PHRED \
  --text-fields CLIN_SIG,HGVSp

# Add new variant scores without overwriting existing transcripts or consequences
warptile annotate --store "$STORE" --input clinvar.vcf.gz --merge --text-fields CLNSIG

# Join a gene-level table in place (auto-detects SYMBOL/GENE/HGNC_SYMBOL/GENE_ID/ENSEMBL_GENE_ID)
warptile annotate --store "$STORE" --gene-table gnomad_constraint.tsv.gz --fields LOEUF,pLI

# Re-import after adding samples (verified by SHA-256)
warptile annotate --store "$STORE" --refresh
```

Effects and scores are stored per `(allele, gene)`, so a LoF call in one gene is not assigned to an
overlapping gene. `--transcripts-with MANE_SELECT` or `CANONICAL` filters transcripts before
aggregation.

Conflicting transcript values take the maximum by default (minimum for scores like `SIFT` and
`LOEUF`, nearest-to-zero for `DISTANCE`; override with `FIELD:min`, `FIELD:max`, `FIELD:abs`).
Missing scores stay `NA`.

If the command is killed, it stops VEP too. A VEP that a wrapper script starts without `exec` keeps running.

Attach canonical 9-class consequence tags directly with `--contig`, `--pos` (or `--allele`), and
`--consequence missense,loss-of-function,synonymous,splice,intronic,intergenic,regulatory,structural,repeat-expansion`.

## Samples, regions, coverage, and fields

- **Sample table (`warptile samples`)**: Manage attributes, tags (fixed lists), and saved groups
  (live filter expressions). The sample table ([spec](spec/sample-table-v2.md)) is not encrypted; do
  not put clinical diagnoses in tag names. Subject rows are removed when a subject is erased.
  ```bash
  warptile samples --store "$STORE" --input samples.tsv
  warptile samples --store "$STORE" --add-tag ukb --set batch=7 --samples @ids.txt
  warptile samples --store "$STORE" --save-group 'eur_cases=ancestry == EUR and status == 2'
  warptile samples --store "$STORE" --add-tag freeze1 --samples 'eur_cases and ukb'
  ```
- **Region sets (`warptile regions`) and schema discovery (`warptile fields`)**:
  ```bash
  warptile regions --store "$STORE" --add targets=exome_targets.bed.gz
  warptile fields --store "$STORE" --stats
  ```
- **Coverage and capture kits (`warptile coverage`)**: Stores optional banded depth tracks from
  `mosdepth` (`per-base` or `quantized`), `bedGraph`, `bigWig`, or `d4tools view`
  ([spec](spec/wcov-layer-v1.md)). When `--min-depth` is passed to an analysis command, genotypes
  below the threshold become missing for carriers and non-carriers alike; missing genotypes never
  become `0/0`. `--list FILE` takes a headerless tab-separated file (`sample<TAB>path`, one line per
  sample), and samples pointing to the same path share one track.
  ```bash
  warptile coverage --store "$STORE" --list depth.tsv --levels 10,20 --out depth_summary.tsv
  warptile coverage --store "$STORE" --list kits.tsv --targets
  ```

## Exporting data (`warptile export`)

```bash
warptile export --store "$STORE" --format vcf --callset-id 3 --output single.vcf.gz
warptile export --store "$STORE" --format vcf --sites-only --regions chr1:1-100000 --output -
warptile export --store "$STORE" --format bcf --samples 'ukb and age >= 60' --output cohort.bcf
warptile export --store "$STORE" --format pgen --output-prefix cohort_plink
warptile export --store "$STORE" --format vcz --bitround 8 --output cohort.vcz
warptile export --store "$STORE" --format parquet --where 'impact >= HIGH' --output lof.parquet
warptile export --store "$STORE" --format arrow-ipc --output cohort.arrow
warptile export --store "$STORE" --format vrs --reference GRCh38.fa.gz --output alleles.vrs.tsv
warptile export --store "$STORE" --format vrs --precise-symbolic --reference GRCh38.fa.gz --output alleles.vrs.tsv
warptile export --store "$STORE" --format vrs-jsonl --precise-symbolic --reference GRCh38.fa.gz --output alleles.vrs.jsonl
```

Supported formats are `vcf`, `bcf`, `pgen` (`.pgen`/`.pvar`/`.psam`), `vcz` (VCF Zarr v2),
`parquet`, `arrow-ipc`, `arrow-json` (supports `--consequence` and `--fields` projection), `vrs`
(GA4GH VRS 2.0 TSV), and `vrs-jsonl` (GA4GH VRS 2.0 JSON Lines emitting `Allele` objects and
deduplicated paired `BND` `Adjacency` objects via a streaming `SQ.*` pre-pass). Passing `--precise-symbolic` resolves precise symbolic `<DEL>` alleles to `ga4gh:VA.*` identifiers
using the loaded FASTA and stored symbolic span (assumes exact breakpoints; filter VCF
`INFO/IMPRECISE`/`CIPOS` calls before ingest or with `--where`). Passing `--output -` streams `vcf`, `bcf`, `arrow-json`,
`parquet`, `arrow-ipc`, `vrs`, or `vrs-jsonl` to stdout while JSON status goes to stderr.

`.vcf.gz` automatically writes `.tbi` (`.csi` beyond `512 Mb`) and `.bcf` writes `.csi`; control
this with `--write-index auto|tbi|csi|none` or `--no-index`. Output files are replaced atomically
only on success. Cohort `vcf`/`bcf` exports write `GT` (and carrier `GQ`, no `DP`) over selected
`--samples`. Alleles that share `POS` and `REF` become one record where the genotypes of these samples
allow it, so the records can differ between two selections; `--split-alleles` writes one per allele.

These exports are `VCFv4.5`, which `vcftools` refuses (it reads up to `4.2`). For `vcftools`, change the first line:
`warptile export ... --output - | sed '1s/VCFv4.5/VCFv4.2/' | vcftools --vcf - ...`.

| Detail | `vcf`, `bcf`, `vcz` | `pgen` |
| --- | --- | --- |
| Phase (`\|` vs `/`) and allele order | Preserved (`PS`/`PGT`/`PID` appear in `--callset-id` exports) | Preserved on heterozygous calls |
| Half-calls (`./1`) | Kept | Converted to missing |
| `FILTER` (`vcf`, `bcf`) | `PASS` if all carriers passed, `WARP_NONPASS` if at least one did not, `.` without carriers | Not written, nor in `vcz` |

## Structural variants (SNV+SV ingest and SV-QTL)

Combine SNV/indel and structural-variant VCFs per sample before ingestion so spanning deletions
(`*`), symbolic SVs (`<DEL>`, `<DUP>`, `<INV>`, `BND`), and point variants share one callset:

```bash
# Merge SNV/indel and SV calls for a sample, then ingest into the store
bcftools concat -a -O z -o sample.combined.vcf.gz sample.snv.vcf.gz sample.sv.vcf.gz
warptile ingest --store "$STORE" --input sample.combined.vcf.gz

# Run SV-QTL / structural-variant association directly over stored symbolic alleles
warptile gwas --store "$STORE" --phenotypes pheno.tsv --where 'type == symbolic' --out sv_qtl.tsv
```

Multi-sample `.gbz` graphs are rejected on `warptile ingest` (use `warptile gbz inspect` or
`warptile gbz svqtl`, or export per-sample VCFs for store ingestion).

## Tandem repeats, methylation, and multi-omic SQL

- `warptile tr ingest --store "$STORE" --input-list tr_files.txt` batches `tralala`/TRGT repeat
  VCFs into per-chunk AEAD `WTRG\x02` shards (`docs/spec/wtr-v2.md`).
- `warptile tr trios --store "$STORE" --pedigree trio.ped --out tr_trios.tsv` identifies CI-separated
  repeat expansions (`child.ci_lo >= parent_max_ci_hi + min_jump`) across autosomes and sex
  chromosomes.
- `warptile meth ingest --store "$STORE" --input-list meth_files.tsv` writes indexed per-person
  `WMTH\x02` files (`docs/spec/wmeth-v2.md`); `warptile meth query --format bedmethyl` exports
  11-column ENCODE/`modkit` `bedMethyl`.
- `warptile meth assoc --store "$STORE" --phenotypes pheno.tsv --regions icrs.bed --out ewas.tsv`
  runs FWL OLS with HC3 robust SEs, genomic inflation `lambda_gc`, and `.wtl` CpG-SNP masking.
- `warptile sql` exposes read-only `repeats`, `methylation`, and `methylation_sites` tables
  (bounded predicates enforced, GDPR live-subject filtered, encrypted sidecars decrypted via store
  keyring).

## GDPR erasure, compaction, cleanup, and Beacon v2

### Subject erasure (`warptile delete --shred-subject ID`)

Removes a subject's key, capsules, genotypes, sample name, coverage/repeat/methylation tracks, all
callset versions, and private-allele annotations and listings. What other people of the same input file
keep can still show where the subject had a variant, see [Files with several people](#files-with-several-people).

- **If interrupted**: Reads refuse the store until a writing command (such as `warptile compact`)
  finishes the scrub. If an *older* Warptile release was interrupted during a shred, private alleles
  may remain in allele lists—re-ingest the store without the erased subject.
- **Files outside the store**: Delete any previously exported `.wloc` files (from `--save-loco`),
  summary tables, or backups that may still reflect the erased subject.

#### Files with several people

A file with several people has a line for each variant that only the erased person had, with calls of the
others such as `0/0`. These are data of the others and stay. They never name the erased person or the
genotype, but show that someone in the file had a variant there:

| Import | What stays of such a line |
| --- | --- |
| All profiles, with and without `--bulk-load` | The position: `AN` there still counts the calls of the others. |
| `clinical-dual` without `--bulk-load` | Also `REF`, `ALT`, `ID` and `INFO`, in the capsules of the others, for example `200 A G 0/0`. |
| `clinical-dual` and `biobank-dual` | The position in the capsules of the others, as the start or end of blocks; with `--bulk-load` also in the site list of the file. |

`delete` prints a note and sets `others_may_show_positions` in its JSON if other people of the file are still
stored, or if the store cannot tell, for example because a callset of the person was deleted before.

In `locus-bcf` and `locus-gt` stores the allele goes together with the `./.` that others have on its line. If it is
imported again later, from another person, those with a reference block over the position count as `0/0` for it and
`AN` is too high by them. Stores with capsules keep the `./.`.

An allele that the person's file named without anybody carrying it (`300 A T 0/0`) can stay listed with `AC=0` in
`locus-*` and quantized `biobank-dual` stores. It does not show whose file named it.

To avoid this and remove what stays, make the store again from a file without the person, here `ID`:

```bash
bcftools view --no-version -s ^ID -c 1 --trim-alt-alleles cohort.vcf.gz -Ob -o remaining.bcf
warptile init --store "$NEW_STORE" --profile clinical-dual
warptile ingest --store "$NEW_STORE" --input remaining.bcf --profile clinical-dual
```

- `-c 1` leaves out lines that none of the others carries, and `--trim-alt-alleles` the unused `ALT` alleles of
  other lines. Without `--no-version`, `bcftools` writes its command with the `ID` into the header, which the
  store keeps.
- `bcftools` recomputes only `AC` and `AN`. Other `INFO` fields such as `AF` or consequences still describe the whole file;
  remove them with `bcftools annotate --no-version -x INFO`. Also look for the `ID` in the header of the file.
- Import all other files, annotations and tracks of the remaining people again. Then delete the old store, its
  keyring, its backups and exports, and the old file.

### Compaction and cleanup

- `warptile compact --store "$STORE" [--stripe N] [--force]` rewrites the tiles of each stripe
  (65,536 subjects) in which at least 5% of registered entries are deleted (or restores
  region-summary speed after deletes or replaces).
- `warptile cleanup --store "$STORE" [--dry-run]` removes outdated immutable files, keeping files
  active within the last 24 hours on `gs://` ([spec](spec/cleanup-v1.md)).

### GA4GH Beacon v2 (`warptile serve`)

```bash
warptile serve --store "$STORE" --beacon-v2 --bind 127.0.0.1:8080 \
  --granularity aggregated --min-count 5 --reference GRCh38.fa.gz \
  --duo-registry consent.wcon --duo-tokens tokens.json
```

The Beacon returns presence (`boolean`), `count`, or `aggregated` summaries—never individual-level
records. Counts below `--min-count` are hidden for both carriers and non-carriers: such an allele is
reported as `exists: false`, like an absent one, and `info.note` of every answer says so. Access can be
restricted by DUO consent codes, and requests without valid permission are refused. Both consent
files are read again when they change, so a withdrawn consent applies from the next request. While one of them
is missing or invalid, queries get status 503 and the reason is logged; `/healthz` still answers. Replace the files with `mv`, so
that no request meets a file that is half written. New samples and contigs are also seen without a restart, but
the VRS ids of a new contig use `--reference` only after one. On a public `--bind` address without `--duo-tokens`, the server warns
that anyone who reaches it can query. For remote
stores, pass `--disk-cache-dir` to enable an encrypted local NVMe read cache
(`--disk-cache-max-bytes`, default 1 GiB).
