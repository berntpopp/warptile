# Getting Started & Ingestion

This guide covers building Warptile, choosing a storage profile, ingesting genomic and pangenome
data, managing callset versions, configuring encryption and cloud stores, and upgrading to the V9
catalog format.

## Build from Source

Warptile targets **Rust 1.95+** (Edition 2024) with `#![forbid(unsafe_code)]` across all crates.

```bash
git clone https://github.com/berntpopp/warptile.git
cd warptile
make dev                                   # Check toolchain and fetch locked dependencies
cargo install --path crates/warptile-cli   # Install `warptile` onto PATH (or `cargo build --release`)
```

Run `warptile <subcommand> --help` for full option lists. Add `--run-record FILE` to any command
to emit a reproducible `RO-Crate` (Process Run Crate 0.5) manifest with CLI options, software
version, and SHA-256 digests of inputs and outputs.

## Initializing a Store & Storage Profiles

Only `init` and `ingest` create a new store; every other command fails if `--store` does not exist.
An existing store keeps its initial profile, coordinate system, and epoch.

```bash
warptile init --store /data/cohort.wt --profile biobank-dual --coord-system GRCh38 --epoch 1
warptile inspect --store /data/cohort.wt
```

### Storage Profiles (`--profile`)

| Profile | Retained Tiers | Default Capsule Mode | Best For |
| --- | --- | --- | --- |
| `clinical-dual` *(default)* | Axis 1 `.blob` + Axis 2/3 `.wtl` + `.wtl.col` | `lossless` | Clinical WGS/WES requiring exact single-sample round-trip (`PS`/`PGT`/`PID`, `DP`/`AD`/`PL`/`SB`/`FT`) alongside fast cohort queries. |
| `biobank-dual` | Quantized Axis 1 `.blob` + `.wtl` + `.wtl.col` | `quantized` | Large biobanks needing `dp`/`ad`/`ab` filtering (depths `> 254` clamped to `255+`) at lower disk cost. |
| `locus-bcf` | Axis 2/3 `.wtl` + `.wtl.col` (skips `.blob`) | — | `bcftools`-equivalent cohort analytics keeping `GQ` and `AD_alt >= 2` witnesses without per-sample capsules. |
| `locus-gt` | Axis 2/3 `.wtl` only (skips `.blob` & `.wtl.col`) | — | `PLINK 2`-equivalent GT-only biobank GWAS/PRS/PCA (`--min-gq` is unavailable because `GQ` is omitted). |

### Coordinate Systems (`--coord-system`)

A store holds a single coordinate system, fixed by `init --coord-system` or the first ingest
(default `GRCh38`). Inputs declared with a different `--coord-system` are rejected; Warptile does
not guess the build from coordinates.

- `hg38` is canonicalized to `GRCh38`; `hg19` and `b37` map to `GRCh37` (note that UCSC `hg19`
  `chrM` differs from `b37`/rCRS).
- `GRCh38`, `GRCh37`, and `T2T-CHM13` automatically configure `chrX`/`chrY` pseudoautosomal
  regions (PAR); other descriptors (e.g. `seqcol` or `pggname`) have no PARs.

## Ingesting Variants (`VCF` / `GVCF` / `BCF`)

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

Key ingestion rules and options:

- **Input sources**: Pass `--input FILE` (repeatable for per-chromosome shards, or `--input -` to
  stream `VCF`/`BGZF`/`BCF` from stdin) or `--input-list paths.txt` (one path per line). Restrict
  to intervals with `--region chr1:1-1000000` (1-based inclusive, clipping `<NON_REF>` blocks and
  using `.tbi`/`.csi` indexes when available).
- **Reference normalization (`--reference genome.fa`)**: Checks `REF` alleles and left-aligns
  indels like `bcftools norm -f` so different variant callers produce identical `AlleleUid`s. Use
  the same `--reference` for every `ingest` and `replace` into a store.
- **Sample mapping (`--samples map.tsv`)**: Tab-separated file with header columns `sample`,
  `subject_id`, and `sex` (`M`, `F`, `unknown`). Every sample in the file must appear in the table
  and vice versa; all IDs are validated before any data is written.
- **Modality & assay scope**: `--modality` selects one of `hifi-wgs`, `ont-wgs`, `srs-wgs`,
  `srs-wes`, `targeted-amplicon`, `snp-array`, `de-novo-assembly`, or `graph-giraffe`. Each
  modality has one static `--assay-scope` BED; supplying a conflicting scope on later ingests is
  rejected. `--site-qc-fail` and `--resolution-pass` accept BED paths or `0`-based `chr:pos[-end]`
  specs. `--partition somatic` routes calls into the physically disjoint somatic partition.
- **Witness threshold (`--min-witness-ad`)**: Minimum `AD_alt` to record a `0/0` sub-threshold
  witness (default `2` on `locus-bcf` to prevent 1-read WES bloat, `1` on dual-axis profiles).

### Fast Cohort Ingest (`--bulk-load` & `--collapse-hom-ref`)

Use `--bulk-load` for multi-sample cohorts in `clinical-dual` and `biobank-dual` (auto-enabled for
`> 16` samples in `locus-bcf` and `locus-gt`). `--collapse-hom-ref` coalesces pure `0/0` calls
(`AD_alt < 2 && VAF < 3%`) into reference-block intervals for `~50–100x` lower RAM.

What `--bulk-load` omits compared to default single-sample ingest:
- Drops `INFO` fields for **all** sites and calls (retaining only structural keys such as `END` and
  `SVTYPE`).
- Drops exact `DP` and `GQ` on plain `0/0` hom-ref calls (retaining the 4-band callability tier and
  `AD` where `AD_alt >= 2`).
- On alternate-carrier calls in `clinical-dual`, retains `GT`, `GQ`, `DP`, `AD`, `PL`, phase sets,
  and `VAF`, while dropping `SB`, `FT`, and custom `FORMAT` tags.

### Imputed Dosages (`--dosages`)

`warptile ingest --dosages` stores `FORMAT/DS` (or `FORMAT/GP`) in a `.wdos` sidecar
([spec](spec/wdos-layer-v1.md)). `gwas` and `prs` automatically use dosages (`--hard-calls` forces
integer copies), and `gwas` emits `ALT_FREQ` and `R2`. Other commands, `--where`, and Step 1 of
`--loco` use hard calls. Missing genotypes stay missing; alleles with zero `GT` copies are not
analyzed. A haploid male call on `chrX` has dosage `0..=1` (matching `plink2 --xchr-model 1`).

## Streaming `PGEN`, `BGEN`, Assemblies & Pangenomes

- **PLINK 2 `.pgen` & UKB `BGEN v1.2`**: Auto-detected or selected with `--format pgen` /
  `--format bgen` (pair `BGEN` with `--sample-file cohort.sample` when sample IDs are external):
  ```bash
  warptile ingest --store "$STORE" --format pgen --input ukb_chr22.pgen --profile locus-gt
  warptile ingest --store "$STORE" --format bgen --input ukb_chr22.bgen --sample-file ukb.sample --dosages
  ```
- **`PAF + FASTA` *de novo* assemblies**: Stream phased assembly alignments with optional
  `Flagger`/`Merqury` callability BEDs:
  ```bash
  warptile ingest --store "$STORE" --format paf --input hap1.paf \
    --fasta hap1.fa.gz --ref-fasta GRCh38.fa.gz --flagger-bed hap1.flagger.bed \
    --haplotype hap1 --paf-min-mapq 20 --subject-id 1 --modality de-novo-assembly
  ```
- **Pangenome graphs (`rGFA`, `GAF`, VG `.gbz`, `WGBZ\x01`)**:
  ```bash
  # Ingest rGFA snarls or GAF walks directly
  warptile ingest --store "$STORE" --format rgfa --input hprc.rgfa --reference-sample GRCh38
  warptile ingest --store "$STORE" --format gaf --input sample1.gaf --rgfa hprc.rgfa --subject-id 1 --modality graph-giraffe

  # Inspect native upstream VG/GBWTGraph .gbz, WGBZ, or HPRC GFA v1.1 W-lines, or encode WGBZ
  warptile gbz inspect --input hprc-v1.1.gbz
  warptile gbz encode --input hprc.gfa --output hprc.wgbz --coord-system HPRC-v1.1
  ```

## Multiple Callset Versions & Replacement

A store can hold multiple callsets per `(subject, modality, partition)`—for example from two
callers or a pipeline upgrade. Exactly one callset per slot is `active` (current); queries,
counts, filters, exports, and analytics read active callsets only.

```bash
# Single-sample atomic v1 -> v2 replacement via CapsuleDiffer
warptile replace --store "$STORE" --old-callset-id 1 --new-callset-id 3 --input sample_v2.vcf.gz --reference GRCh38.fa.gz

# Multi-sample versioning: ingest beside current callsets, compare, then switch
warptile ingest --store "$STORE" --input deepvariant.vcf.gz --keep-current --label deepvariant
warptile callsets --store "$STORE"                              # active vs. kept
warptile callsets --store "$STORE" --compare 1 3 --out diff.tsv
warptile callsets --store "$STORE" --use 3                      # or --use-label deepvariant [--sample A,B]
warptile callsets --store "$STORE" --set-aside 3                # leave slot without an active callset
warptile delete --store "$STORE" --callset-id 1                 # permanently erase a kept version
```

Versioning rules to keep in mind:
- `--keep-current` leaves existing callsets active; `--make-current` promotes the new callsets and
  keeps former ones. Both match multi-sample inputs by sample name (unless `--samples` or
  `--subject-id` is set), commit atomically per person (re-running resumes cleanly), and default to
  `--mode lossless`.
- In `locus-bcf` and `locus-gt`, kept callsets store only the fields retained by the profile,
  `--format arrow-json` works for active callsets only, and a callset replaced via `replace` on its
  first active tenure cannot be restored.
- Quantized callsets can become current with rounded `GQ`/`DP`; somatic and mitochondrial quantized
  callsets cannot because they lack allele fractions.
- `--compare` classifies SNV/indel differences ignoring phase (use `--reference` for indel
  left-alignment). After switching versions adds new alleles, run `warptile annotate --refresh`.
- Deleting an active callset never auto-promotes a kept callset. Sites with zero carriers remain
  listed if a current callset file had them (with a warning if checking requires reading `> 64`
  files). Older Warptile releases refuse to open stores while kept callsets exist.

## Encryption, KMS & Cloud Stores (`gs://`)

- **Default AEAD encryption**: Every `.warp` capsule is encrypted with `WARPENC1` (64-KiB segmented
  `ChaCha20-Poly1305` binding `(callset_id, section_id)` in AAD) using `0600`
  `<store>/warptile_meta/keyring.wkey`. Override with `--keyring PATH` or opt out with
  `--plaintext` (which disables cryptographic key shredding on GDPR erasure).
- **Crypt4GH & Cloud KMS (library API)**: `warptile-capsule` provides `Crypt4GH`-compatible
  envelope DEK hooks and a `KmsKekProvider` Rust library trait for KMS-wrapped per-stripe keyrings
  (`WKEYENC1`, never cached on local NVMe; see [Wave 2 Wire Formats](spec/wave2-wire-formats.md))—these
  are library integration hooks rather than standalone CLI flags.
- **Multi-machine `gs://` stores**: Alleles, annotations, coverage, and regions live in the bucket
  and serialize writers via CAS leases (`--wait-for-writer SECONDS`). Writing an encrypted `gs://`
  store requires `--keyring` or `--local-state-dir` so keys are never lost with `$TMPDIR`.
  Pass `init --share-names` to mirror sample names, VCF headers, and input filenames into the
  bucket (encrypted unless `--plaintext`); use `init --adopt-local-names` for recovery if another
  writer host is lost. The keyring itself is never uploaded—distribute it after imports and replace
  all copies after `delete --shred-subject`. See [Shared State Spec](spec/shared-state-v1.md).

## Upgrading to V9 (`migrate --to-v9`) & Legacy Stores

V9 replaces flat catalog pointer maps with a 2-level binary directory (`WMDR\x01`, `< 4 KiB` root
even at $10^9$ subjects) plus unified in-catalog `WALP` allele pages and encrypted `WCSP` sample
pages for sub-second million-sample lazy opens.

```bash
warptile migrate --store "$STORE" --to-v9 --dry-run
warptile migrate --store "$STORE" --to-v9 --backup-manifest pre-v9.manifest.bin
# Atomic forward CAS rollback if needed:
warptile migrate --store "$STORE" --rollback-to-flat
```

### Stores of Older Releases

Stores created before ingest rules were recorded remain readable (`ingest_rules_version: 0` in JSON
status), with four caveats:
1. Hom-ref calls lacking `GQ` or `DP` were stored as uncalled (lowering `AN`); re-ingest source
   files into a new store to correct.
2. One-base deletions did not emit `*` onto other files' alleles, and longer `*` deletions used
   karyotype ploidy rather than call ploidy.
3. Multi-record positions derived `AN` from the most complete call at the position rather than per
   record.
4. Legacy saved policy excludes hom-ref calls with `GQ < 20` from `AN` and treats `DP=0` as
   uncalled (`query`/`an` override via `--min-gq 0`; `prs`/`gwas` follow the saved policy).
