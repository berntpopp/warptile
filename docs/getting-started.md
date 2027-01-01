# Getting Started and Ingestion

## Build from source

Building Warptile requires **Rust 1.95** or later (Edition 2024).

```bash
git clone https://github.com/berntpopp/warptile.git
cd warptile
make dev                                   # Check toolchain and fetch locked dependencies
cargo install --path crates/warptile-cli   # Install `warptile` onto PATH (or `cargo build --release`)
```

For a faster, smaller HPC build without the embedded DataFusion SQL engine (`warptile sql`), omit
the default `sql` feature while keeping `mimalloc`:

```bash
cargo install --path crates/warptile-cli --no-default-features --features mimalloc
# or: cargo build --release -p warptile-cli --no-default-features --features mimalloc
```

Run `warptile <subcommand> --help` for full option lists. Add `--run-record FILE` to any command to
save its options, software version, and SHA-256 digests of inputs and outputs as an RO-Crate
(Process Run Crate 0.5).

## Initializing a store and storage profiles

Only `init` and `ingest` create a new store; every other command fails if `--store` does not exist.
An existing store keeps its initial profile, coordinate system, and epoch.

```bash
warptile init --store /data/cohort.wt --profile biobank-dual --coord-system GRCh38 --epoch 1
warptile inspect --store /data/cohort.wt
```

### Storage profiles (`--profile`)

| Profile | Files kept | Default capsule mode | Use for |
| --- | --- | --- | --- |
| `clinical-dual` *(default)* | Capsules (`.blob`), cohort tiles (`.wtl`), call details (`.wtl.col`) | `lossless` | Clinical WGS or WES when each sample must be exported exactly as imported alongside fast cohort queries. |
| `biobank-dual` | Quantized capsules (`.blob`), cohort tiles (`.wtl`), call details (`.wtl.col`) | `quantized` | Large biobanks needing `dp`, `ad`, and `ab` filtering (depths `> 254` clamped to `255+`) at lower disk cost. |
| `locus-bcf` | Cohort tiles (`.wtl`) and call details (`.wtl.col`) | — | Cohort analyses needing `GQ` without per-sample export. Keeps `0/0` calls with at least 2 alternate reads. |
| `locus-gt` | Cohort tiles (`.wtl`) only | — | GWAS, PRS, and PCA from genotypes alone. `GQ` is not stored, so `--min-gq` is unavailable. |

An export of one callset (`--callset-id`) from a `lossless` capsule imported without `--bulk-load` has the
header, `QUAL`, `FILTER`, `INFO` and sample values of the source. The `FORMAT` fields can be in another
order, and one without any value is left out. Reference blocks of gVCF files keep `GQ` and `MIN_DP`, but not the `REF` base (`N`), `DP` and
`PL`, so keep the source gVCF if you will call genotypes jointly. `--bulk-load` also joins blocks, which changes their `GQ`
and `END`.

### Coordinate systems (`--coord-system`)

A store holds a single coordinate system, fixed by `init --coord-system` or the first ingest
(default `GRCh38`). Inputs declared with a different `--coord-system` are rejected; Warptile does
not guess the reference build from coordinates.

- `hg38` is canonicalized to `GRCh38`; `hg19` and `b37` map to `GRCh37` (note that UCSC `hg19`
  `chrM` differs from `b37`/rCRS).
- `GRCh38`, `GRCh37`, and `T2T-CHM13` automatically configure `chrX` and `chrY` pseudoautosomal
  regions (PAR); other descriptors (such as `seqcol` or `pggname`) have no PARs.

## Ingesting variants (VCF, gVCF, BCF)

```bash
# Single clinical gVCF with reference left-alignment and modality metadata
warptile ingest --store "$STORE" --input sample1.g.vcf.gz --reference GRCh38.fa.gz \
  --callset-id 1 --subject-id 1 --modality hifi-wgs --karyotype xy

# Targeted panel with static assay scope and resolution-pass BED
warptile ingest --store "$STORE" --input panel.vcf.gz --reference GRCh38.fa.gz \
  --callset-id 2 --subject-id 2 --modality targeted-amplicon \
  --assay-scope panel.bed --resolution-pass panel.bed

# Multi-sample or per-chromosome biobank cohort via --input-list and --bulk-load
warptile ingest --store "$STORE" --input-list vcfs.txt --samples sample_map.tsv \
  --reference GRCh38.fa.gz --modality srs-wgs --bulk-load
```

### Import options

#### Input sources and regions

Pass `--input FILE` (repeatable for per-chromosome shards, or `--input -` to stream VCF, BGZF, or
BCF from stdin) or `--input-list paths.txt` (one path per line). Restrict imports to intervals with
`--region chr1:1-1000000` (1-based inclusive; clips `<NON_REF>` blocks and uses `.tbi`/`.csi`
indexes when present).

#### Reference normalization

`--reference genome.fa` verifies `REF` alleles and left-aligns indels like `bcftools norm -f` so
different callers produce the same allele ID. Use the same `--reference` for every `ingest` and
`replace` into a store.

#### Sample mapping

`--samples map.tsv` takes a tab-separated table with header columns `sample`, `subject_id`, and
`sex` (`M`, `F`, `unknown`). Every sample in the input must appear in the table and vice versa; all
IDs are validated before anything is written.

#### Modality, assay scope, and partitions

`--modality` selects `hifi-wgs`, `ont-wgs`, `srs-wgs`, `srs-wes`, `targeted-amplicon`,
`snp-array`, `de-novo-assembly`, or `graph-giraffe`. Each modality has one static `--assay-scope`
BED; a conflicting scope on a later ingest is rejected. `--site-qc-fail` and `--resolution-pass`
accept BED paths or `0`-based `chr:pos[-end]` specs. `--partition somatic` stores calls separately
from germline data.

`--min-witness-ad` sets how many alternate reads a `0/0` call needs before those reads are recorded.
The default is `2` for `locus-bcf` and `1` for the dual profiles.

### Fast cohort ingest (`--bulk-load` and `--collapse-hom-ref`)

Use `--bulk-load` for multi-sample cohorts in `clinical-dual` and `biobank-dual` (auto-enabled for
`> 16` samples in `locus-bcf` and `locus-gt`). `--collapse-hom-ref` merges plain `0/0` calls
(`AD_alt < 2` and `VAF < 3%`) into reference blocks to lower memory use.

Compared with default single-sample ingest, `--bulk-load` omits:
- `INFO` fields for all sites and calls (keeping only structural keys such as `END` and `SVTYPE`).
- Exact `DP` and `GQ` on plain `0/0` calls (keeping the callability level and `AD` where
  `AD_alt >= 2`).
- `SB`, `FT`, and custom `FORMAT` tags on alternate-carrier calls in `clinical-dual` (while keeping
  `GT`, `GQ`, `DP`, `AD`, `PL`, phase sets, and `VAF`).

### Imputed dosages (`--dosages`)

`warptile ingest --dosages` stores `FORMAT/DS` (or `FORMAT/GP`) in a `.wdos` sidecar
([spec](spec/wdos-layer-v1.md)). `gwas` and `prs` use dosages automatically (`--hard-calls` uses
genotypes instead), and `gwas` emits `ALT_FREQ` and `R2`. Other commands, `--where`, and step 1 of
`--loco` use hard calls. Missing genotypes stay missing; alleles of which nobody has a whole `GT`
copy are analyzed, too. A haploid male call on `chrX` has dosage `0..=1` (matching
`plink2 --xchr-model 1`).

## PGEN, BGEN, assemblies, and pangenomes

- **PLINK 2 `.pgen` and UKB `BGEN v1.2`**: Auto-detected or selected with `--format pgen` or
  `--format bgen` (pair `BGEN` with `--sample-file cohort.sample` when sample IDs are external):
  ```bash
  warptile ingest --store "$STORE" --format pgen --input ukb_chr22.pgen --profile locus-gt
  warptile ingest --store "$STORE" --format bgen --input ukb_chr22.bgen --sample-file ukb.sample --dosages
  ```
  `BGEN` does not say which allele is `REF`. Warptile takes the first, as in UK Biobank files, and warns.
  `plink2 --export bgen-1.2` writes `REF` last unless `ref-first` is given: import such a file with
  `--bgen-alleles ref-last`, or `REF` and `ALT` are exchanged. `--bgen-alleles ref-first` states the
  default order, without the warning.
- **`PAF + FASTA` *de novo* assemblies**: Stream phased assembly alignments with optional Flagger
  or Merqury callability BEDs:
  ```bash
  warptile ingest --store "$STORE" --format paf --input hap1.paf \
    --fasta hap1.fa.gz --ref-fasta GRCh38.fa.gz --flagger-bed hap1.flagger.bed \
    --haplotype hap1 --paf-min-mapq 20 --subject-id 1 --modality de-novo-assembly
  ```
- **Pangenome graphs (`rGFA`, `GAF`, VG `.gbz`)**:
  ```bash
  # Import rGFA snarls or GAF walks directly
  warptile ingest --store "$STORE" --format rgfa --input hprc.rgfa --reference-sample GRCh38
  warptile ingest --store "$STORE" --format gaf --input sample1.gaf --rgfa hprc.rgfa --subject-id 1 --modality graph-giraffe

  # Inspect a VG .gbz, .wgbz, or HPRC GFA v1.1 graph, or convert it to Warptile's .wgbz format
  warptile gbz inspect --input hprc-v1.1.gbz
  warptile gbz encode --input hprc.gfa --output hprc.wgbz --coord-system HPRC-v1.1
  ```

## Multiple callset versions and replacement

A person can have several callsets for one assay and partition, for example from two callers or a
pipeline upgrade. One callset is active, and all queries, counts, filters, exports, and analyses
read only the active callset.

```bash
# Replace one sample's callset atomically
warptile replace --store "$STORE" --old-callset-id 1 --new-callset-id 3 --input sample_v2.vcf.gz --reference GRCh38.fa.gz

# Import beside current callsets, compare, then switch
warptile ingest --store "$STORE" --input deepvariant.vcf.gz --keep-current --label deepvariant
warptile callsets --store "$STORE"                              # list active and kept callsets
warptile callsets --store "$STORE" --compare 1 3 --out diff.tsv
warptile callsets --store "$STORE" --use 3                      # or --use-label deepvariant [--sample A,B]
warptile callsets --store "$STORE" --set-aside 3                # leave slot without an active callset
warptile delete --store "$STORE" --callset-id 1                 # permanently erase a kept version
```

### Rules

- `replace` reads the new file with the `--max-spanning-del-bp` of the callset that it replaces. Imports of
  older versions did not record this limit: if it was not the default, import the file into a new store.
- `--keep-current` leaves existing callsets active; `--make-current` promotes the new callsets and
  keeps the former ones. Both match multi-sample inputs by sample name (unless `--samples` or
  `--subject-id` is set), save each person separately so an interrupted run can be repeated, and
  default to `--mode lossless`.
- In `locus-bcf` and `locus-gt`, kept callsets store only the fields retained by the profile,
  `--format arrow-json` works for active callsets only, and a callset removed by `replace` cannot be
  restored if it was never set aside before.
- Quantized callsets can become active with rounded `GQ` and `DP`; somatic and mitochondrial
  quantized callsets cannot because they lack allele fractions.
- `--compare` classifies SNV and indel differences ignoring phase (use `--reference` for indel
  left-alignment). After switching versions adds new alleles, run `warptile annotate --refresh`.
- Deleting an active callset does not activate a kept one. Older Warptile releases cannot open a
  store while kept callsets exist; see [Kept Callsets v1](spec/callset-versions-v1.md) for site-list
  retention details.

## Encryption and cloud stores

- **Default capsule encryption**: Per-sample capsules (`.warp`) and repeat or methylation tracks
  (`.wtr`, `.wmeth`) are encrypted with ChaCha20-Poly1305. The key file is
  `<store>/warptile_meta/keyring.wkey`, created with `0600` permissions (owner-readable only).
  Cohort genotype tiles (`.wtl`, `.wtl.col`), the local sample table (`samples.json`), and local
  coverage (`.wcov`) and dosage (`.wdos`) files are **not** encrypted, so restrict access to the
  whole store with filesystem permissions or disk encryption. Pass `--keyring PATH` for another key
  file, or `--plaintext` to disable encryption (erasure then cannot rely on key destruction).
- **Crypt4GH and cloud KMS (library API)**: Crypt4GH envelope handling and cloud KMS-wrapped
  per-stripe keyrings are available through the `warptile-capsule` Rust library rather than as CLI
  flags; see [Extension Open Wire Formats](spec/wave2-wire-formats.md).
- **Multi-machine `gs://` stores**: Only one machine can write at a time; other writers wait up to
  `--wait-for-writer SECONDS`. Writing an encrypted `gs://` store requires `--keyring` or
  `--local-state-dir` so keys are not lost when `$TMPDIR` is cleared. Uploaded copies of
  `coverage/`, `dosages/`, `tr/`, and `meth/` are encrypted in the bucket unless `--plaintext` is
  set. Pass `init --share-names` to mirror sample names, VCF headers, and input filenames into the
  bucket (encrypted unless `--plaintext`); use `init --adopt-local-names` for recovery if a writer
  host is lost. The keyring file itself is never uploaded—distribute it after imports and replace
  all copies after `delete --shred-subject`. See [Shared State of a Bucket Store v1](spec/shared-state-v1.md).

## Upgrading to V9 (`migrate --to-v9`) and legacy stores

The V9 catalog lets commands read only the parts of the catalog they need, so large stores open
faster.

```bash
warptile migrate --store "$STORE" --to-v9 --dry-run
warptile migrate --store "$STORE" --to-v9 --backup-manifest pre-v9.manifest.bin
# Return to the previous catalog format if needed:
warptile migrate --store "$STORE" --rollback-to-flat
```

### Stores of older releases

Stores created before ingest rules were recorded remain readable (`ingest_rules_version: 0` in JSON
status), with four caveats:

1. Hom-ref calls lacking `GQ` or `DP` were stored as uncalled (lowering `AN`); re-ingest source
   files into a new store to correct.
2. One-base deletions did not emit `*` onto other files' alleles, and longer `*` deletions used
   karyotype ploidy rather than call ploidy.
3. Multi-record positions derived `AN` from the most complete call at the position rather than per
   record.
4. Legacy saved policy excludes hom-ref calls with `GQ < 20` from `AN` and treats `DP=0` as
   uncalled (`query` and `an` override via `--min-gq 0`; `prs` and `gwas` follow the saved policy).

Stores of version 0.6.2 and before (`ingest_rules_version: 1`) can hold these errors:

1. No-calls with `FORMAT/CN` are carriers. Ingest each such file again with `--make-current`:
   `warptile ingest --store "$STORE" --input sample.vcf.gz --make-current`, with the other options of the first
   import. Files per chromosome need a new store, as each would replace the whole genome of the person.
2. Some missing genotypes of PGEN and BGEN files are `0/0` or `*`. Import these files into a new store; a
   second import into the same one adds everybody again.

Version 0.6.2 does not repair anything in this way: it reads the file by its own rules.

In stores with `ingest_rules_version: 2` and before, a missing or half call of one caller (`srs-wes`, `sv-rd`, `sv-sr`)
can hide the complete call of another one of the same person, see
[compatibility](compatibility.md#several-callers-of-one-person). Import the files into a new store to correct it.
