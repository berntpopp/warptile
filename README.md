# Warptile

**Warptile** (`warptile`) is an open-standards Rust storage and query engine
designed for billion-sample genomic variant (`VCFv4.2`–`v4.5` / `GVCF` / `BCFv2.2`)
and pangenome (`rGFA` / `GAF`) cohorts ($N = 10^9$ subjects,
$C = 3\text{–}5 \times 10^9$ multi-technology callsets and *de novo* assemblies).

## Three-Axis MVCC Architecture

```mermaid
flowchart TB
    subgraph Ingest["Open-Standards Ingest (warptile-io)"]
        VCF["VCFv4.2-v4.5 / GVCF / BCFv2.2 (noodles, bounded headers)"]
        ASM["PAF / GAF de novo Assemblies (-strand revcomp, S/H clips)"]
        RGFA["rGFA Bidirected Per-Contig Snarls & Novel Seq (sha512t24u)"]
    end

    subgraph Axis1["Axis 1 — Immutable Capsules (.warp / .blob, WiscKey Tier)"]
        WARP[".warp v1 Capsules (Lossless Clinical & Quantized Biobank)"]
        HDR["SHA-256 HeaderTemplateStore & Provenance Diff"]
        ENC["WARPENC1 AEAD + AAD & 0600 FileEnvelopeKeyring (GDPR Shred)"]
        PACK["Content-Addressed .blob Packs (64 Capsules, PutMode::Create)"]
        DIFF["Streaming CapsuleDiffer O(|Ev1| + |Ev2|)"]
    end

    subgraph Catalog["Partitioned MVCC Catalog & Compaction (warptile-catalog)"]
        MNF["Compact CAS Root Manifest + Partitioned KV (cs/subj/pack/tile/vec/ann)"]
        WAL["Durable ShardedMemWal (WWAL Segments + Bounded L0 Backpressure)"]
        DV["StripeMvccVector (Inline <1 KiB / Puffin PFA1)"]
        COMP["5%-Tombstone Batched StripeCompactor + Unreferenced Object GC"]
    end

    subgraph Axis2["Axis 2 — Locus-Major Super-Tiles (.wtl, Unified Cold/Hot Tier)"]
        WTL[".wtl Super-Tiles + Zero-Copy SuperTileView (WTOC + SoA AlleleUid)"]
        COI["Slim 16B-Node coitrees BoundaryIndex (Zero Lookback)"]
        PLANES["Common (2W PBWT / 16-Hop Complement LD) vs RareMiniBlock v2 (~2.8B/singleton)"]
        COL["Single-Framed Detached .wtl.col Sub-Columns & RankCellOverlay"]
        ANN["Co-Partitioned .wtl.ann AlleleAnnotationTable (Unified 9-Class)"]
    end

    subgraph Axis3["Axis 3 — Complement-BSI AN & Register-Fused Cascade (warptile-stripe)"]
        BSI["Complement-Polarity 4-Band BSI (16 x 4 kb + XOR Deltas)"]
        STAR["SpanningDeletion (*) & PAR/non-PAR Vectorized Ploidy"]
        L1["Register-Fused VPOPCNT + rayon Billion-Subject ANDNOT Cascade"]
        SOM["Physically Disjoint Somatic Partition (WSOM)"]
    end

    subgraph Export["Query & Export Surface"]
        ANOUT["Exact AC / AN_NON_STAR / STAR_AC / Concordance"]
        ARROW["Streaming 8,192-Row Apache Arrow RecordBatchReader"]
        PGEN["C++ plink2-Conformant .pgen (vrtype 0/4/6/7) + .pvar / .psam"]
        VCFOUT["Lossless VCFv4.5 (LAA/LAD/LPL) / BCFv2.2 & Cohort Summary"]
    end

    VCF --> WARP
    ASM --> WARP
    RGFA --> WARP
    WARP --- HDR
    WARP --- ENC
    WARP --> PACK
    WARP --> DIFF
    DIFF --> WAL
    PACK --> MNF
    WAL --> MNF
    DV --> MNF
    DV --> COMP
    COMP --> WTL
    WTL --- COI
    WTL --- PLANES
    WTL --- COL
    WTL --- ANN
    WTL --> BSI
    BSI --> L1
    STAR --> L1
    DV --> L1
    WTL -. "Isolated" .-> SOM
    L1 --> ANOUT
    PLANES --> ARROW
    ANN --> ARROW
    PLANES --> PGEN
    WARP --> VCFOUT
    ANOUT --> VCFOUT
```

- **Axis 1 — Immutable Callset & Assembly Capsules (`.warp`, WiscKey Blob Tier)**:
  Self-contained `CallsetId(u64)` capsules packed up to `64` per content-addressed
  `.blob` pack (`WPBL\x01`, `PutMode::Create`) for single-IOP `GetRange` reads,
  bounded streaming Zstd contig groups (`MAX_SECTION_BYTES = 128 MiB`), SHA-256
  deduplicated `VcfHeaderTemplate`s, default-on `WARPENC1` 64-KiB segmented
  `ChaCha20-Poly1305` AEAD envelopes binding `(callset_id, section_id)` in AAD
  (including an encrypted contig directory and zeroizing `0600`
  `FileEnvelopeKeyring` for persistent GDPR crypto-shredding), `LosslessClinical`
  & `QuantizedBiobank` (`OTHER_ALT`) modes, `PafGafAssemblyCapsule`, and an
  $O(|E_{v1}| + |E_{v2}|)$ streaming `CapsuleDiffer`.
- **Axis 2 — Locus-Major `SubjectStripe` Super-Tiles (`.wtl`, Unified Query Tier)**:
  `SubjectStripeId = GlobalSubjectId >> 16` ($W = 65{,}536$ humans/stripe,
  `LocalSubjectId(u16)`), sparse `ModalitySlot(0..=7)` writing `0` bytes outside
  `AssayScope`, `64 kb` genomic / `rGFA`-snarl windows × up to `256` stripes,
  zero-copy `SuperTileView<Bytes>` backed by a `WTOC` section-offset directory and
  6-column SoA `AlleleUid` table (`~66 µs` point query at `32,768` alleles), slim
  `16 B`-node `coitrees` boundary-crossing surrogates, Common (`k_stripe >= 512`:
  `2W = 131,072` phased-haplotype PBWT / 16-hop complement LD-difflist / Roaring +
  `carriers \ pass` deficit) vs. columnar `RareMiniBlock` v2 (`k_stripe < 512`:
  `32`-site checkpoints, FoR deltas, flat raw `u16` carriers, and cross-site
  bit/nibble planes at **`~2.78 B/singleton`**), `SubthresholdAltWitness`,
  single-framed detached `FieldId(u32)` `.wtl.col` sub-columns, and co-partitioned
  `.wtl.ann` `AlleleAnnotationTable`s using a single canonical 9-class
  `ConsequenceClass`/`ConsequenceSet`.
- **Axis 3 — Complement-Polarity BSI `AN`, Spanning Deletions (`*`) & Cascade**:
  Window-clipped 4-band callability encoded as complement-polarity Roaring
  bitplanes with per-subblock `is_complement` flips, `16 × 4 kb` checkpoints +
  sparse XOR deltas, `SpanningDeletion (*)` planes (`star_het`, `star_hom`),
  vectorized Roaring `LocusPloidyMasks` (`PAR`/`non-PAR` sex karyotypes +
  `PloidyException`), `chrM` `LogHeteroplasmy`, a physically disjoint Somatic
  partition (`WSOM\x01`), and a zero-allocation register-fused `ANDNOT`
  precedence cascade fanning out across `rayon` threads (**`~103 ms`** for
  `15,259` stripes = `1,000,013,824` humans at 4 modalities on 4 vCPUs;
  **`9.67 Gelem/s`**).

## Workspace Crates

| Crate | Responsibility |
| --- | --- |
| `warptile-core` | Fixed-width wire newtypes, `AlleleUid` hashed with the GA4GH `sha512t24u` function (Warptile's own identifiers, not VRS IDs), unified `ConsequenceClass`/`ConsequenceSet`, `VCFv4.5` `LAA`/`LAD`/`LPL`, panic-free `WireWriter`/`WireCursor`, core traits |
| `warptile-codec` | 3-byte LUT `AlleleSnvCodec`, `EpochDeltaStream`, L1d-resident `14.5 KiB` `FsstSymbolTable` (`> 1.1 GiB/s` decompress), `2W` PBWT / 16-hop LD `CommonPlaneBlock`, columnar `RareMiniBlock` v2 + `WitnessPlane`, vectorized `ComplementBsiWindow` & `SpanningDeletionPlane` |
| `warptile-capsule` | `.warp` v1 reader/writer, `HeaderTemplateStore`, `WARPENC1` AEAD + AAD `ChaCha20EnvelopeCryptor` & `0600` `FileEnvelopeKeyring` (`zeroize`), bounded Zstd decoder, `PafGafAssemblyCapsule`, streaming `CapsuleDiffer` |
| `warptile-stripe` | `.wtl` `SuperTile` & zero-copy `SuperTileView<B>`, slim `coitrees` `BoundaryIndex`, single-framed `.wtl.col` `DetachedColumn` + `RankCellOverlay`, `.wtl.ann` `AlleleAnnotationTable`, `SomaticPlane`, register-fused `rayon` cascade & `StripeCascadeBenchUnit` |
| `warptile-catalog` | Compact CAS `ManifestSnapshot` + partitioned KV (`cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`), `PutMode::Create` `.blob`/`.wtl` objects, durable `WWAL` `ShardedMemWal` with L0 backpressure, batched 5%-tombstone `StripeCompactor`, lazy LRU `SuperTileView` cache, GDPR shred scrub & GC |
| `warptile-io` | `noodles` VCFv4.2–v4.5 / GVCF (`<NON_REF>`/`<*>`, haploid `PL`, `LAA=.`, `0/0` collapsing, symbolic SV `StructuralClaim`) / BCFv2.2 I/O, streaming bidirected per-contig `rGFA` & `-`-strand `GAF`, `8,192`-row streaming Arrow `RecordBatchReader`, C++ `plink2`-conformant `.pgen` (`vrtype` `{0, 4, 6, 7}`) |
| `warptile-cli` | `warptile` CLI binary with default `FileEnvelopeKeyring`, advisory `.write.lock`, atomic `NamedTempFile` sidecars, BED `--assay-scope` / QC flags, and all subcommands |

## CLI Quickstart (18 Subcommands)

Run `cargo run -p warptile-cli -- <subcommand> --help` for full option details.
All store subcommands encrypt `.warp` capsules by default with `<store>/warptile_meta/keyring.wkey`
(override with `--keyring <PATH>` or opt out with `--plaintext`) and serialize local mutations
with an advisory lock on `<store>/warptile_meta/.write.lock`. Writing an encrypted `gs://` store
requires `--keyring` or `--local-state-dir`. Only `init` and `ingest` create a store; every other
command fails when `--store` does not exist.

Several machines can use one `gs://` store. The list of alleles, annotations, coverage and regions are
kept in the bucket. One machine at a time changes the store; others wait (`--wait-for-writer SECONDS`).
Sample names, VCF headers and names of input files stay in `--local-state-dir` of the machine that
wrote last. Commands that need them stop on other machines until its `warptile_meta/` is copied there.
`init --share-names` keeps them in the bucket too, encrypted unless the store is `--plaintext`. The
keyring is never uploaded: copy it after every import, and replace every copy after
`delete --shred-subject`, since it still names the subject. [Details](docs/spec/shared-state-v1.md).

| Subcommand | Purpose |
| --- | --- |
| `init` | Bootstrap a local Warptile MVCC store directory and `0600` `keyring.wkey`; an existing store keeps its profile and epoch |
| `ingest` | Ingest `VCF`/`GVCF`/`BCF` or streaming `rGFA`/`GAF` (with optional `--assay-scope` BED & QC flags); `--samples map.tsv` assigns subjects and sex per sample; `--reference genome.fa` checks `REF` and left-aligns indels like `bcftools norm -f`, so that files of different callers have the same alleles (use it for all files of a store, and for `replace`); all ids are checked before anything is stored |
| `replace` | Atomically replace callset `v1 -> v2` (`--old-callset-id` / `--new-callset-id`) via `CapsuleDiffer`; the input must have exactly one sample. For more samples see [versions](#several-callsets-of-a-person---keep-current-callsets---use) |
| `delete` | Retract the current callset, or erase one that is stored beside it (`--callset-id`), or irreversibly GDPR crypto-shred & scrub a subject (`--shred-subject`) |
| `query` | Query `carriers`, sub-threshold `0/0` `witnesses`, `consequence`-filtered alleles, or a region `summary` (`--min-gq` as in `an`) |
| `an` | Compute Three-Factor `AC` / `AN_NON_STAR` / `STAR_AC` for every allele at a position (`alleles` array) and cross-technology concordance; `--min-gq 0\|20\|30` filters hom-ref calls |
| `annotate` | Import genes, effects and scores for all alleles from VEP, SnpEff or tables (`--input`), without rewriting genotypes; or attach canonical 9-class `ConsequenceClass` annotations (`structural`, `repeat-expansion`, `loss-of-function`, etc.) |
| `export` | Export a single callset (`vcf`, `bcf`, `arrow-json`) or the cohort (`vcf`, `bcf`, `arrow-json`, PLINK 2 `pgen`, VCF Zarr `vcz`) |
| `compact` | Run batched single-stripe `.wtl` compaction for eligible (`>= 5%` tombstone) or `--force` stripes; `--force` also restores the speed of region summaries after a `delete` or `replace` |
| `inspect` | Print MVCC manifest sequence, encryption status, stripe statistics, callset count, and `.blob` packs |
| `prs` | Polygenic scores: per subject and trait, the sum of weight times copies or imputed dosage (`--weights`) |
| `samples` | Tags (cohorts), attributes (case status, batch, quality metrics) and saved groups of samples: add, change, remove or print them |
| `coverage` | Optional: add the sequencing depth of samples (`mosdepth`, `bedGraph`, `bigWig`) or the target regions of capture kits, for `--min-depth` |
| `fields` | Show what filters can refer to in this store: fields, values, groups, technologies, region sets |
| `cleanup` | Delete outdated files, which every change of a store leaves behind; `--dry-run` only shows their number and size. Commands that change a store delete what they made outdated unless another command is reading it, and `compact` deletes all of it, so this is for stores of older versions and after interruptions. In `gs://` stores, files that were current in the last 24 hours stay |
| `callsets` | List the callsets: person, technology, status, and since this release the name, SHA-256, date and `--label` of the file each was read from. Choose the current one (`--use`, `--use-label`, `--set-aside`) or compare two (`--compare`) |
| `regions` | Add, remove or list named sets of regions from `BED` files, for `in_bed(NAME)` in filters |
| `gwas` | Association of every allele with quantitative or, with `--case-control`, case-control traits (`--phenotypes`), optionally adjusted for `--covariates` |
| `compound-het` | Finds persons with two selected alleles of a gene on different copies of the chromosome. Class `trans` is proven by genotype, parents or phase; `possible` means assumed compound heterozygous: two heterozygous alleles without proof. [Definitions](docs/spec/compound-het.md) |
| `de-novo` | Finds alleles that children have and their parents do not, for all trios of a pedigree in one pass. The class tells whether a parent has reads of the allele (`possible_mosaic`). [Definitions](docs/spec/de-novo.md) |
| `roh`, `upd` | `roh` finds runs of homozygosity of all persons in one pass (`--out`), with their total length for each person (`--totals`, [method](docs/spec/roh.md)). `upd` finds uniparental disomy in trios: isodisomy and heterodisomy with the sites that only one parent explains ([method](docs/spec/upd.md)) |
| `ld`, `pca`, `ancestry` | Lists nearly independent alleles (`--indep-pairwise`) or groups those of a `gwas` table (`--clump`) as `plink2` does, and calculates principal components of ancestry or places further people among them. `ancestry` gives the [genetic similarity to labelled reference groups](docs/spec/ancestry.md) |
| `heteroplasmy` | Shows the fraction of each mitochondrial allele in children beside that in their mothers. [Definitions](docs/spec/heteroplasmy.md) |
| `gene-test` | Tests the rare alleles of each gene together: burden, `SKAT`, `ACAT-V` and their combination, for the traits of `gwas` and masks over an annotation |
| `bench` | Micro-benchmark of the cascade kernel: repeats one synthetic stripe in memory (`rayon` or `--single-thread`). Not a cohort query benchmark |

Copy-paste runnable workflow:

```bash
STORE=/tmp/warptile-demo

# 1. Initialize encrypted store and inspect initial MVCC manifest
warptile init --store "$STORE" --epoch 1
warptile inspect --store "$STORE"

# 2. Ingest WGS + targeted BED callsets, replace v1 -> v2, annotate, and query AN / carriers / consequences
warptile ingest --store "$STORE" --input sample_v1.vcf --callset-id 1 --subject-id 1 --modality hifi-wgs --karyotype xy
warptile ingest --store "$STORE" --input panel.vcf --callset-id 2 --subject-id 2 --modality targeted-amplicon --assay-scope panel.bed --resolution-pass panel.bed
warptile replace --store "$STORE" --old-callset-id 1 --new-callset-id 3 --input sample_v2.vcf
warptile annotate --store "$STORE" --contig chr1 --pos 101 --consequence missense,structural
warptile an --store "$STORE" --contig chr1 --pos 101
warptile query --store "$STORE" --mode carriers --contig chr1 --pos 101
warptile query --store "$STORE" --mode consequence --contig chr1 --start 0 --end 1000 --consequence structural

# 3. Export single-callset and cohort views (VCF, BCF, Arrow JSON, PLINK 2 .pgen)
warptile export --store "$STORE" --format vcf --callset-id 3 --output single_s1.vcf
warptile export --store "$STORE" --format vcf --output cohort.vcf.gz
warptile export --store "$STORE" --format vcf --sites-only --regions chr1:1-100000 --output -
warptile export --store "$STORE" --format bcf --output cohort.bcf
warptile export --store "$STORE" --format arrow-json --consequence missense --output cohort.arrow.json
warptile export --store "$STORE" --format pgen --output-prefix cohort_plink

# 4. GDPR crypto-shred + sidecar scrub, .wtl stripe compaction, and cascade kernel micro-benchmark
warptile delete --store "$STORE" --callset-id 2 --shred-subject 2
warptile compact --store "$STORE" --force
warptile bench --stripes 15259 --modalities 4
```

### Ingest and export behaviour

- `--samples` takes a tab-separated table with the header columns `sample`, `subject_id` and `sex`
  (`M`, `F`, `unknown`). A row without a matching sample, or a sample without a row, is an error.
- A store holds one coordinate system, fixed by `init --coord-system` or the first ingest (default
  `GRCh38`). Input declared with another `--coord-system` is refused; the build of a file is not
  detected. `hg38` is stored as `GRCh38`, and `hg19` and `b37` as `GRCh37`; the `chrM` of UCSC
  `hg19` differs from the others. `GRCh38`, `GRCh37` and `T2T-CHM13` set the pseudoautosomal regions
  of `chrX` and `chrY`; other names have none.
- A modality has one assay scope; `--assay-scope` is refused if its active callsets have another or none.
- Capsules default to `--mode quantized` in a `biobank-dual` store and to `lossless` otherwise.
- Cohort `vcf`/`bcf` contain one column per active germline sample with `GT` (and `GQ` of carriers).
  `--sites-only` writes only the counts. `--regions chr:start-end[,...]` (1-based, inclusive,
  overlap) and `--samples NAME[,...]` restrict the export; counts follow the selected samples.
- Cohort exports count every called genotype and have no `DP`. Separator (`|` or `/`) and allele
  order are those of the source in `vcf`, `bcf` and `vcz`; `pgen` keeps them for heterozygous calls.
  Data compacted by a version that did not keep phase in tiles is exported unphased. Phase sets
  (`PS`, or `PGT` and `PID`) are only in capsules, and only their exports have them. A record's `FILTER` is `PASS` if
  any carrier passed, `WARP_NONPASS` if none did, and `.` without carriers. A source `FILTER` of `.`
  is stored as passing.
- A haploid call is exported as `1` and a half-call as `./1` or `1|.`, as in the source. For data
  compacted by a version that did not record this, the karyotype decides.
- Uncalled genotypes are missing in every format. A half-call such as `./1` keeps its called allele
  in `vcf`, `bcf` and `vcz`; a `pgen` hardcall cannot express it and is written as missing.
- Output files are replaced only after the export succeeded. `--output -` streams `vcf`, `bcf` and
  `arrow-json` to standard output, and the JSON status goes to standard error. A `.vcf.gz` file gets a
  `.tbi` index (`.csi` for positions beyond 512 Mb) and a `bcf` file a `.csi`, unless `--no-index`.

### Several callsets of a person (`--keep-current`, `callsets --use`)

A store can hold several callsets per person, technology and germline or somatic partition, for
example of two callers or of a newer pipeline. One of them is current. Queries, counts, filters,
cohort exports and tests use the current ones only, as if the others had never been loaded.

```bash
warptile ingest --store "$STORE" --input deepvariant.vcf.gz --keep-current --label deepvariant
warptile callsets --store "$STORE"                              # `active` is current, `kept` is not
warptile callsets --store "$STORE" --compare 1 3 --out diff.tsv
warptile callsets --store "$STORE" --use 3                      # or --use-label deepvariant [--sample A,B]
warptile export --store "$STORE" --callset-id 1 --format vcf --output former.vcf
warptile delete --store "$STORE" --callset-id 1                 # erases the version for good
```

- **Profiles.** In `locus-bcf` and `locus-gt` a callset that is not current is stored with the fields that
  the profile keeps. Persons with one callset need no more space than before. A callset that `replace`
  replaced while it was current for the first time is gone there and cannot become current again.
- In these two profiles `--compare` and `--callset-id` exports show missing genotypes and sites that a
  file does not have alike, and `--format arrow-json` works for current callsets only.
- `--keep-current` leaves the current callsets in place, `--make-current` keeps the former ones and
  makes the new ones current. Both take files with many samples and match them with the store by name;
  `--samples` or `--subject-id` tell the subjects otherwise. A person without a current callset gets one.
- Each person changes atomically. After an interruption, repeat the command: finished persons are
  skipped. Loading the same file again changes nothing.
- `--set-aside ID` leaves a technology of a person without a current callset. After `delete` of the
  current one, no other becomes current by itself.
- `--compare` counts alleles that only one callset has, that both have with different genotypes, and
  equal ones, for SNVs and indels. Indels are left-aligned only with `--reference`. Phase is ignored.
- With these options capsules default to `--mode lossless`. A quantized callset can become current,
  but with rounded `GQ` and `DP`; somatic and mitochondrial ones cannot, as they lack fractions.
- Sites without a carrier are listed if a file of a current callset has them. If more than 64 files
  would have to be read to decide this, such sites stay listed with `AC=0`, with a warning.
- Run `annotate --refresh` after a change brought new alleles. Erasing a version also erases annotations of
  alleles that only callsets which are not current have.
- Older releases refuse to open a store with kept callsets. They can again once none is left.

### Imputed dosages (`ingest --dosages`) and scores (`prs`)

`ingest --dosages` also stores `FORMAT/DS`, or else `GP`, for `gwas` and `prs`, which then use dosages in place of
whole copies (`--hard-calls`: not) and `gwas` adds `ALT_FREQ` and `R2`. Missing genotypes stay missing. Other
commands, `--where` and step 1 of `--loco` use whole copies. An allele without any copy in `GT` is not analysed.
Results equal those of `plink2` with `--vcf FILE dosage=DS` ([format](docs/spec/wdos-layer-v1.md)). A male with
a haploid call on `chrX` has dosage 0 to 1, as with `--xchr-model 1`; by default, `plink2` doubles it.

### Stores of older releases

Stores of releases that recorded no ingest rules can still be read and extended, but their counts
differ from those of a new store in four ways:

- **Data.** Hom-ref genotypes without `GQ` or without `DP` were stored as not called. `AN` is too low
  where the source files have such genotypes, and they are reported as missing. No option corrects
  this. Ingest the source files into a new store:
  `warptile init --store NEW`, then `warptile ingest --store NEW --input FILE ...`.
- **Spanning deletions.** Deletions of one base left no `*` on other files' alleles at that base, and
  the `*` of longer ones has the ploidy of the karyotype, not of the genotype with the deletion.
  Only a new store corrects this.
- **Several records at one position.** `AN` of each allele rests on the most complete call of a sample at
  the position, not on the record of that allele. Only a new store corrects this.
- **Policy.** The store keeps its saved policy, which leaves hom-ref genotypes with `GQ` below 20 out of
  `AN`, and stores those added later with `DP=0` as not called. `query` and `an` count them with
  `--min-gq 0`. `prs` and `gwas` always use the saved policy, so they need a new store.

Commands that report `AN` or hom-ref genotypes, or add data, warn about this. Their JSON status has the
`policy` used and `ingest_rules_version`, the lowest one of the active callsets (`0`: older releases).

### What `--bulk-load` does not keep

Use `ingest --bulk-load` for files with many samples in `clinical-dual` and `biobank-dual`: their default import
takes far longer and stores much more. `locus-bcf` and `locus-gt` import more than 16 samples at once anyway. In
every profile it leaves out `INFO`, and of plain hom-ref calls `DP` and the exact `GQ` (a band remains, and
`AD` if 2 or more reads show the allele). Of calls with an allele, `clinical-dual` keeps `GT`, `GQ`, `DP`, `AD`,
`PL`, phase sets and `VAF`, but not `SB`, `FT` or others. The default import into it keeps them all.

### Erasing a subject (`delete --shred-subject`)

- The subject's genotypes, capsules, key, sample name and annotations of its private alleles are
  erased, and with them every listed allele that only this subject carried. Alleles that nobody
  carried before stay listed. `delete --callset-id` treats the list of alleles alike. All versions of
  the subject's callsets are erased.
- If the command is interrupted, the store refuses to be read until the erasure is finished. Any
  command that writes to the store finishes it first, for example `warptile compact`.
- An older release that was interrupted during a shred may have left private alleles in the lists.
  Ingest such a store again without the subject.
- **Capsules of other people can still name a private allele.** Without `--bulk-load`, a lossless capsule keeps
  the source line of every record of its sample. If the subject was ingested from a multi-sample file,
  the capsules of the others hold that line with its `ALT` alleles and `INFO`, for example `AC=1`,
  although not with the subject's genotype or name. They are not rewritten. With `--bulk-load`, sites
  that a sample does not carry are kept in one site list per file instead, from which the allele is
  erased. To remove the rest, ingest the others again from a file without the subject.
- Where such a line gives another person no genotype, but the position has a call, `AN` of the allele
  still leaves that person out after the erasure. In `locus-bcf` and `locus-gt` no capsule keeps the line,
  so it is forgotten with the last carrier. The allele then has the `AN` of its position.

### Annotation (`annotate --input`)

```bash
warptile annotate --store "$STORE" --vep vep --fields gnomADe_AF -- --cache --offline --af_gnomade   # runs VEP
warptile annotate --store "$STORE" --input sites.vep.vcf.gz --fields gnomADe_AF,CADD_PHRED         # reads its output
warptile query --store "$STORE" --mode summary --contig chr1 --annotation default --out chr1.tsv
```

- `--vep PROGRAM -- OPTIONS` runs Ensembl VEP or [vep-rs](https://github.com/natera-open-source/vep-rs) on all alleles of the
  store. For files, `export --format vcf --sites-only` writes the alleles; run VEP with `--vcf`, `--json` or, with
  `--uploaded_allele`, `--tab` or the Parquet of vep-rs, and with `--allele_number` for records with several alleles. All give
  the same annotation in the tests. Use `--vcf` for `INFO` and frequencies of known variants, which `JSON` has elsewhere.
- Reads VEP `CSQ`, the field `vep` of gnomAD, SnpEff `ANN`, and tables with `CHROM POS REF ALT` and any of `GENE GENE_ID IMPACT
  CONSEQUENCE LOF`. Annotating again replaces one small file; genotypes are not touched.
- Effects and numbers are kept per allele and gene, so a loss-of-function effect or score in one gene never
  counts for its neighbour. If genes differ, tables separate their numbers by `;` in the order of `GENE`.
  `--transcripts-with MANE_SELECT` leaves out other transcripts.
- `annotate --refresh` repeats the last import of `--name` from the same files, which are checked by SHA-256.
  Use it after adding samples, and if a command says that an older version wrote the annotation.
- If transcripts disagree, the highest number counts, but the lowest for `SIFT`, `LOEUF` and the like. `--fields X:min` chooses.
- A missing number stays `NA` and is never zero. Alleles that the input lacks are reported and shown as
  `NA`. `inspect` lists the annotations with the digest of each input and the annotator's versions.
- `--text-fields CLIN_SIG,HGVSp` keeps text, per allele and gene. Lists such as
  `Pathogenic/Likely_pathogenic` are divided into their terms. ClinVar's `VCF` can be read directly with
  `--text-fields CLNSIG`.
- Several annotations can exist side by side (`--name`). The format is described in
  `docs/spec/wann-layer-v1.md`.

### Filters (`--where`)

```bash
warptile query --store "$STORE" --where 'impact >= MODERATE and rare(gnomADe_AF, 0.001) and none(controls, hom)' --out hits.tsv
warptile query --store "$STORE" --where 'any("CHILD", het) and none(parents, carrier and gq >= 20)' \
  --group 'parents=family == 7 and role == parent' --out new.tsv
warptile compound-het --store "$STORE" --where 'impact >= HIGH' --pedigree family.ped --out persons.tsv
warptile de-novo --store "$STORE" --where 'rare(gnomADe_AF, 0.0001)' --pedigree family.ped --out new.tsv
warptile export --store "$STORE" --format vcf --where 'gene == PKD1 and af < 0.01' --output pkd1.vcf.gz
warptile gene-test --store "$STORE" --traits status --case-control --where 'lof == HC or CADD_PHRED >= 25' --out genes.tsv
```

- One language for `query`, `export`, `gwas`, `gene-test`, `compound-het` and `de-novo`: fields of the allele (`pos`,
  `type`, `af`, `carriers`, `hwe`), of the annotation (`gene`, `impact`, `effect`, `lof` and all fields given to
  `annotate`), and genotypes of a person or group (`any`, `all`, `none`, `count`, `frac` of `carrier`, `het`,
  `hom`, `called`, `gq >= 20`, `depth >= 20`) and `af`, `hwe` and `callrate` of a group. `in_bed(NAME)` or `in_bed(@FILE)` keeps regions.
- `dp`, `ad` and `ab` are the read depth in the VCF, the reads of the allele and the quotient of
  both: `any("CHILD", het and dp >= 10 and 0.25 <= ab <= 0.75)`. This needs the profile `clinical-dual` or
  `biobank-dual`; the latter knows depths above 254 only as "255 or more".
  `none(parents, ad >= 2)` also drops alleles of which a `0/0` parent has reads.
- Groups come from the sample table (`warptile samples`): `cases`, `controls`, or any condition such as
  `count(age >= 60, carrier) >= 2`. `--define NAME=EXPR` and `--definitions FILE` name parts of expressions.
- An allele with several genes is tested for each gene by itself, and `GENE` lists those that fit.
- A missing value is neither true nor false. `unknown` in the output counts the alleles that were left out
  for this reason; `missing(x)` and `rare(x, LIMIT)` handle them. Misspelt names are errors.
- Only sites, annotation and stored counts are read, and genotypes only for alleles that these leave
  undecided. The reference is `docs/spec/filter-language.md`.

### Association tests (`gwas`)

```bash
warptile gwas --store "$STORE" --phenotypes traits.tsv --covariates covariates.tsv \
  --covar-names AGE,SEX,PC1,PC2 --out gwas.tsv
```

- Each trait is regressed on the dosage of each allele with an intercept and the covariates. For
  quantitative traits, `N`, `AC`, `AN`, `BETA`, `SE`, `T_STAT` and `P` equal those of
  `plink2 --glm hide-covar omit-ref` (or `allow-no-covars` without `--covariates`) at biallelic
  autosomal sites. A multi-allelic site is tested one allele at a time; `plink2` fits its alleles
  jointly.
- Both tables have the sample name (or `id:<number>`) first and then numeric columns. `NA`, `nan`,
  `.` and empty cells are missing. `-9` is a number. `--covar-names` picks covariate columns (default: all).
  A name for `--out` that ends in `.gz` compresses the table (`BGZF`) to about a quarter.
- A subject takes part if it has the trait, every covariate and a genotype at the site. The t
  distribution has `N - k - 2` degrees of freedom for `k` covariates.
- A covariate with one value among the subjects of a trait is ignored for it and listed in
  `constant_covariates_ignored`. Covariates that correlate above 0.999, or whose variance inflation factor
  exceeds 50, are an error (the `plink2` defaults). If the genotype or the missing genotypes of a site push the
  predictors over these limits, its statistics are `NA`. Covariates need no rescaling.
- Without `--case-control` every trait is treated as quantitative, including one with only two values.
  Sex is not added on `chrX`.
- A covariate column of text is a category, as in `plink2`: every value but the most frequent one gets an indicator,
  named like `batch=b2`. `--categorical` does the same for numbers. A mix of numbers and text is an error.
- `--model dominant`, `recessive` or `hetonly` tests for at least one copy, two copies, or one copy and another allele,
  as `plink2 --glm` does. On chrX, which PLINK 2 then skips, the single copy of a man counts like two.
- `--condition chr1:55039974:G:T,...` makes alleles covariates, as `plink2 --condition-list` does: an allele that is only
  linked with them loses its effect. People without a genotype of one of them are left out.

With `--case-control`, traits are 1 for cases and 0 for controls (or 2 and 1, as in PLINK files). The model is logistic:

- Every allele gets a score test (`TEST` = `SCORE`; `BETA` is then a one-step estimate). If its p-value is
  below 0.05, or there are fewer than 10 cases or controls per predictor, Firth's penalised regression replaces
  it (`FIRTH`), which stays reliable with few cases and rare alleles. `BETA` is the log odds ratio.
- `FIRTH_APPROX` keeps the covariate effects fixed, for traits with fewer than 10 cases or controls per
  predictor and p-values of at least 0.1 in 1,000 or more samples. `Z` is then usually within 0.05 of the exact test,
  up to 0.8 with few cases and very rare alleles. `--exact-firth` turns it off (6 times the CPU time). `FIRTH` is always
  exact, unless `--fast-firth` saves less than a fifth of the time for alleles with few carriers (`Z` 9.03 for 9.00 at worst).
- `BETA` and `SE` of `FIRTH` rows equal `plink2 --glm firth`. `P` is not the same: it comes from the
  penalised likelihood ratio (`Z` is its signed root), where `plink2` uses `BETA / SE`.
- For cases and controls the table has the subjects with and without a genotype, `AC` and `AN`. A small `P_MISSING`
  (Fisher's exact test) means that they were not sequenced equally well, so an association can be an artefact.
- Relatives need a correction, see [Relatives](#relatives-relatedness).

`--min-gq 20` (or `30`) treats homozygous-reference calls of lower quality as missing. Consider it for gVCF
input: some callers write `0/0` with `GQ=0` where no read covers the site, and by default such a call counts.
A store with the `locus-gt` profile keeps no qualities, so there the option is an error.

Extreme values of a quantitative trait make p-values of rare alleles far too small. Warptile warns about
such traits; `--rank-normalize` replaces the values by normal quantiles of their ranks.

People, alleles and genotypes are chosen with the language of [Filters](#filters---where), here and in `gene-test`:

```bash
warptile gwas --store "$STORE" --traits status --case-control --samples 'sex == 2 and age >= 60 and batch != 3' \
  --where 'af(tested) >= 0.01 and callrate(tested) >= 0.98 and hwe(tested_controls) >= 1e-6' \
  --genotypes 'gq >= 20 and dp >= 10 and (hom or 0.25 <= ab <= 0.75)' --max-p 1e-5 --out hits.tsv
```

- `--samples` leaves out people without the attribute, and the status tells how many. All commands take it alike.
- `--genotypes` makes a call missing, never `0/0`, for each allele that fails; `gq` and `dp` rule out all its alleles.
  It asks calls with an alternate allele only and `--min-gq` the others, so give both; `--min-depth` is for all.
- `--max-p` writes fewer lines; the status has the number of all tests and `lambda_gc`.

### Relatives (`relatedness`)

```bash
warptile relatedness --store "$STORE" --out related.tsv --unrelated keep.txt --pedigree family.ped
warptile gwas --store "$STORE" --phenotypes traits.tsv --related related.tsv --out gwas.tsv   # keeps everybody
warptile pca --store "$STORE" --keep keep.txt --out pcs.tsv     # ancestry, for --covariates; relatives are projected
```

`relatedness` calculates the kinship of all pairs with the robust KING estimator. The counts and the
kinship equal `plink2 --make-king-table` on the same positions. These are positions on autosomes with one
alternative allele, `--min-maf` 0.01 and `--min-call-rate` 0.95, thinned evenly to 500,000.

- `RELATION` is `duplicate` (or identical twin), `parent_child`, `siblings`, `second_degree` or `third_degree`.
  With raw calls add `--min-gq 20`, else errors make `parent_child` look like `siblings`. A warning tells of too few data.
- `--unrelated` writes many samples of which no two are related. `--pedigree` lists pairs that differ from it (swaps).

With `--related`, `gwas` and `gene-test` fit a mixed model per trait: relatives share a polygenic effect
in proportion to their kinship. The status has its share of the variance (`polygenic_share`).

- Quantitative traits: restricted maximum likelihood, then generalised least squares with a t-test.
- Case-control: the logistic mixed model of `GMMAT` (penalised quasi-likelihood), with Firth's
  regression as without relatives. The model is known to underestimate `polygenic_share` for such traits,
  which are often better served by `--keep` if a family has several cases.
- Missing genotypes count as the mean dosage.
- Only the listed pairs are related, best those with a kinship above 0.0442. Add ancestry with `--covariates pcs.tsv`
  from `pca`: ten components of the common alleles that `ld` would list ([method](docs/spec/pca-loadings-v1.md)).

`gwas --loco` also accounts for a prediction of the trait from common alleles of all other autosomes, by ridge
regression as in REGENIE. Many small effects then inflate the test less and hide fewer alleles. It needs data of the
whole genome and some hundred people. It plans with half of the free memory (`--loco-memory`). Quantitative traits (and
`XTY`) are tested less the prediction; for case-control traits it is a covariate. Add `--related` for close relatives.

### Sex (`sex-check`)

```bash
warptile sex-check --store "$STORE" --out sex.tsv                        # compares with the sex given at ingest
warptile sex-check --store "$STORE" --out sex.tsv --pedigree family.ped  # or with a PED/FAM file
```

The estimate never uses the stated sex. It combines, outside the pseudoautosomal regions:

| Evidence | Columns | Says |
|---|---|---|
| genotypes on chrX | `X_F` (as `plink --check-sex`), `X_HET_PER_HOMALT` | one or two different copies |
| genotypes on chrY | `Y_CALLED` | whether there is a chrY, in cohorts of 20 or more with and without one |
| read depth | `X_DEPTH`, `Y_DEPTH` (autosomes = 1), `Y_READS` | number of copies: `X0`, `XXY`, `XYY`, `XXX` |

- Depth comes from the coverage file of a sample (`warptile coverage`), or else from its genotypes: the
  median `DP` of the variants, and the blocks of a gVCF for the presence of chrY. Stores without
  capsules (`locus-gt`, `locus-bcf`) have no `DP`. `mosdepth --quantize` files show only whether there is
  a chrY; `per-base` and `bigWig` files show the number of copies.
- `KARYOTYPE` is `NA` if the depth is between two numbers of copies, as in a mosaic, or if the evidence
  does not decide. `SEX` is `unclear` if one chrX and no chrY show in genotypes only, or if a man's
  single chrX is heterozygous, which points to DNA of two people.
- A man who lost chrY in all sequenced cells looks like `X0`. One copy needs data from about 15 Mb of chrX or more.
- `X_HAPLOID` is the part of the genotypes on chrX that the variant caller wrote with one copy. It did
  so because it was told or assumed the sex, so these are not taken as evidence of a man.

### Sample table (`samples`)

```bash
warptile samples --store "$STORE" --input samples.tsv     # sample  status  batch  kit  mean_depth ...
warptile samples --store "$STORE" --add-tag ukb --set batch=7 --samples @ids.txt
warptile samples --store "$STORE" --save-group 'eur_cases=ancestry == EUR and status == 2'
warptile samples --store "$STORE" --add-tag freeze1 --samples 'eur_cases and ukb'     # now a fixed list
```

- Columns are free; `sex` is the karyotype given at ingest. A category with only cases or controls is an error.
- A **tag** is a fixed list of persons, a **saved group** a condition that follows the data. Both are groups in all
  filters (`af(ukb) < 0.01`). `ingest` and `replace` also take `--tag`, `--set` and `--sample-info TABLE`.
- The table (`docs/spec/sample-table-v2.md`) is **not encrypted** (no diagnoses in tag names!), and is erased with the subject.

### Coverage and capture kits (`coverage`, optional)

```bash
mosdepth --no-per-base --quantize 0:10:20: S1 S1.bam
warptile coverage --store "$STORE" --list depth.tsv            # sample <tab> file, one line per sample
warptile coverage --store "$STORE" --list kits.tsv --targets   # sample <tab> BED of its capture kit
warptile gene-test --store "$STORE" --traits status --case-control --min-depth 10 --out genes.tsv
```

- Nothing changes unless `--min-depth` is given. Then every genotype at a position with fewer reads is
  missing, for carriers and non-carriers alike, so groups sequenced differently are compared only where
  both were observed. It never turns a missing genotype into a reference genotype.
- The results equal those of a cohort in which these genotypes were missing from the start.
- Reads `mosdepth` `per-base` and `quantized` files, `bedGraph` and `bigWig`; for `D4` files use the
  output of `d4tools view`. Depth is kept as levels (`--levels`, default 10 and 20), not as exact numbers.
- Samples with different kits can be mixed: each has its own track, and samples of a kit share one.
- Files with exact depths also give the mean depth of chrX and chrY to `sex-check`. Add files of older
  releases again for that.
- A sample has one track for all its data. It is erased with the subject; the format is in
  `docs/spec/wcov-layer-v1.md`.
- `--out` writes the bases at each depth per sample, which `samples --input` reads as covariates.
- `gwas --case-control` reports missing genotypes per group and their p-value; `gene-test` leaves out
  alleles by `--min-call-rate` (per group) and `--max-call-rate-difference`.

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
  Alleles with up to 10 copies are first collapsed into one, as in REGENIE.
- Alleles with a genotype in less than 90% of the cases or of the controls are left out
  (`--min-call-rate`, column `LOW_CALL_RATE`), because such differences look like association.
- `SKAT` without the corrections below equals the R package on its test cohorts. By default the tests are
  corrected for few cases. Under the null, with 85 cases among 3,202 people, `P < 0.001` was 0.85 times
  as frequent as it should be.

## Verification Contract

```bash
make dev        # Verify toolchain and fetch locked dependencies
make quality    # rustfmt check, clippy --all-targets -D warnings, <=649-line gate
make test-fast  # Unit tests for libraries and binaries
make ci-check   # quality + full workspace tests (incl. proptest & differential oracle) + rustdoc -D warnings
make bench      # Quick Criterion smoke run across all benchmark suites
```

## Criterion Benchmark Suites

```bash
cargo bench --locked -p warptile-codec --bench sfs_postings -- --quick   # omit `-- --quick` for all samples
cargo bench --locked -p warptile-capsule --bench capsule_differ -- --quick
cargo bench --locked -p warptile-stripe --bench billion_subject_cascade -- --quick
```

- `sfs_postings`: SFS compression ratios (`bytes/carrier`) and throughput across
  `RareMiniBlock` v2 and `CommonPlaneBlock`, `AlleleSnvCodec`, `EpochDeltaStream`, `FsstSymbolTable`, and
  vectorized `ComplementBsiWindow`.
- `capsule_differ`: $O(|E_{v1}| + |E_{v2}|)$ `CapsuleDiffer::diff_replace`,
  `diff_delete`, and streaming `diff_readers` at `1,000` and `10,000` records
  (`1%` mutated) plus `.warp` v1 `LosslessClinical` vs. `QuantizedBiobank` I/O.
- `billion_subject_cascade`: single-stripe (`65,536` subject slots) L1 cascade
  (`~27 µs` 4-mod), zero-copy `SuperTileView<Bytes>` `32,768`-allele point query
  (`~66 µs`), and a kernel micro-benchmark that evaluates **one synthetic stripe
  `15,259` times** (as many slots as $10^9$ humans would need), single-threaded and
  `rayon`-parallel. It reads no store and no distinct subjects, so it says nothing
  about query time on a cohort of that size.

## Google Cloud Storage (`gs://`) & Spot VM Validation

`warptile-catalog` and `warptile-cli` natively support Google Cloud Storage (`gs://bucket[/prefix]`) via `object_store`'s `gcp` backend (Application Default Credentials / GCE metadata server) with single-RTT `if-generation-match` CAS manifests:

```bash
# Run Tier D cold GCS GetRange latency benchmark (.blob + .wtl)
warptile bench --store gs://my-bucket/scratch/tier-d --gcs-iterations 50 --plaintext
# Provision co-located us-central1 bucket + auto-expiring 32-vCPU Spot VM
GCP_PROJECT=<your-project> ./scripts/gcp/provision_spot_vm.sh

# Execute Tiers A-D (GIAB trio, 1kGP/gnomAD + real C++ plink2 --validate, 10^9 cascade, GCS GetRange)
gcloud compute ssh warptile-spot-bench --zone=us-central1-a -- \
  'GCS_BUCKET=warptile-bench-<your-project> AUTO_SHUTDOWN=1 bash -s' < scripts/gcp/run_tiers_a_to_d.sh

# Clean up Spot VM and scratch prefix (keeps gs://<bucket>/reports/)
GCP_PROJECT=<your-project> ./scripts/gcp/teardown.sh
```

`make gcs-check` runs a store lifecycle and several machines against `scripts/gcs/fake_gcs.py`, a local
stand-in for Cloud Storage. The results must equal those of a local store, also with failed requests,
lost replies and `kill -9`. `scripts/gcs/real.sh` does the same on a real bucket: a lifecycle, crashes at
every point, two machines at once, and commands that outlast a sign-in. **Soft delete is on by default
for new buckets and keeps deleted objects for 7 days**, so turn it off (and leave versioning off) if a
shred must take effect immediately.

## Binary Format Specifications

- [`.warp` Capsule & `.blob` Pack Format v1](docs/spec/warp-capsule-v1.md) and [`.wtl` Super-Tile & Sidecar Format v1](docs/spec/wtl-supertile-v1.md)
- [Independent Alleles and Clumping](docs/spec/ld-pruning.md), [PCA Loadings](docs/spec/pca-loadings-v1.md), [Cleanup of Outdated Files](docs/spec/cleanup-v1.md) and [Shared State of a Bucket Store](docs/spec/shared-state-v1.md)
- [Kept Callsets: Manifest, WAL and Pending Record](docs/spec/callset-versions-v1.md), [Compact Catalog Pages](docs/spec/catalog-pages-v2.md) and [Sample Table](docs/spec/sample-table-v2.md)
- [`WPHS` Phase Block v1](docs/spec/wtl-phase-v1.md) and [Window Count Summaries (`.wsum`) v4](docs/spec/wsum-v4.md), [Tiles Divided into Parts](docs/spec/tile-parts-v1.md), [Packed Objects](docs/spec/packed-objects-v1.md), and the [Packed Allele Directory, `WSD2` Star Plane and `WBS5` Callability](docs/spec/wtl-packed-v1.md)
