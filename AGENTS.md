# Warptile Repository Guidance

Shared instruction source for all coding agents working in `warptile`.
Keep vendor entry files (`CLAUDE.md`, `GEMINI.md`) as thin `@AGENTS.md` pointers.

## Architecture (Three-Axis MVCC)

1. **Axis 1 — Immutable Callset & Assembly Capsules (`.warp`, WiscKey Blob Tier)**:
   Immutable `CallsetId(u64)` capsules packed up to 64 per `.blob` pack, seekable
   Zstd contig groups, SHA-256 deduplicated VCF header templates, optional
   `Crypt4GH`-compatible envelope DEK hooks, Lossless Clinical & Quantized Biobank
   modes, `AssemblyCapsule` trait boundary, and $O(|E_{v1}| + |E_{v2}|)$ streaming
   `CapsuleDiffer`.
2. **Axis 2 — Locus-Major `SubjectStripe` Super-Tiles (`.wtl`, Hot Query Tier)**:
   `SubjectStripeId = GlobalSubjectId >> 16` ($W = 65{,}536$ humans/stripe,
   `LocalSubjectId(u16)`), sparse `ModalitySlot(0..=7)`, `64 kb` window × up to
   256 stripes per Super-Tile, `coitrees`-indexed boundary-crossing surrogates,
   Super-Tile-local Common (`k_stripe >= 512`) vs. Rare (`k_stripe < 512`) plane
   split, `SubthresholdAltWitness`, detached `FieldId(u32)` sub-columns, rank
   cell overlays, `AlleleUid` pangenome/VRS generalization, and co-partitioned
   `AlleleAnnotationTable`.
3. **Axis 3 — Complement-Polarity BSI `AN`, Spanning Deletions (`*`) & Ploidy**:
   Window-clipped 4-band callability encoded as complement `Uncallable` Roaring
   bitplanes with `is_complement` polarity flip + `4 kb` checkpoints + XOR deltas,
   `SpanningDeletion (*)` bitplanes, `PAR`/`non-PAR` sex-karyotype masks,
   `PloidyException`, `chrM` `LogHeteroplasmy`, physically disjoint Somatic
   partition, and Three-Factor Callability + 8-KiB L1-cache bitwise `ANDNOT`
   precedence cascade.

## Engineering Contract

```bash
make dev        # Check toolchain and fetch locked dependencies
make hygiene    # Seconds, compiles nothing: fmt, <650 lines, privacy, typos, workflows, scripts
make quality    # hygiene + clippy --all-targets -D warnings (also without default features)
make test-fast  # Unit tests for libs and bins
make ci-check   # Everything CI runs for a pull request; run before pushing code
make bench      # Quick criterion benchmark smoke run
```

- **Edition 2024**, stable Rust, 10-crate workspace under `crates/`.
- **`#![forbid(unsafe_code)]`** across all crates.
- **Strict Clippy lints** (`all`, `pedantic`, `unwrap_used`, `expect_used`,
  `panic`, `cast_possible_truncation`, `indexing_slicing` denied in non-test code).
  Never use slice indexing `s[i]`, truncating `as` casts, `.unwrap()`,
  `.expect()`, or `panic!()` outside tests/benches.
- **File size budget**: Every authored source, config, script, and doc file MUST
  contain **fewer than 650 physical lines** (`<= 649`), enforced by
  `scripts/check_file_size.sh` (`Cargo.lock` excluded).
- **Wire types**: Use explicit `u16`/`u32`/`u64` (`ByteOffset`, `ByteLen`,
  `CohortCount`, `LocalSubjectId`, `SubjectStripeId`) — never `usize` or `i32`
  for wire offsets or cohort counts.
- **Zero lock-in**: Open binary specs live in `docs/spec/`.

## Privacy, Security & Public-Hygiene Rules

This is a public repository. Every commit, PR, issue, comment, and release note
MUST obey these non-negotiable rules:

- **Zero credentials or secrets**: Never commit API keys, tokens (`ghp_*`,
  `github_pat_*`, `AKIA*`, `AIza*`, `sk-ant-*`, `sk-proj-*`), passwords,
  private keys (`BEGIN ... PRIVATE KEY`), `.env` files, service-account JSONs,
  or personal email addresses (`@gmail.com`, etc.). Direct security reports to
  GitHub Private Security Advisories only.
- **Zero patient, clinical, or private-cohort data**: Never commit PHI, real
  sample/patient IDs, private study/cohort names, or unpublished cohort metrics
  in code, tests, fixtures, docs, commit messages, issues, or releases. Use
  only synthetic identifiers (`S1`, `PROBAND`, `cohort_a`) or explicitly public
  reference datasets (e.g., 1000 Genomes, GIAB, Coriell, HPRC). Scrub binary
  and compressed test fixtures (e.g., reheader VCF/BCF/BAM/CRAM files with
  `bcftools reheader` or `samtools reheader -P`) before committing so embedded
  command lines, paths, and sample headers never leak private metadata.
- **Zero local, HPC, or private infrastructure paths**: Never commit personal
  workstation paths (`/home/<user>`, `/Users/<user>`), HPC login/compute
  hostnames, institutional cluster/NFS/CephFS/Lustre/GPFS paths (`/ifs/...`,
  `/gpfs/...`, `/data/cephfs...`, `/work/groups/...`), private RFC-1918 IP
  addresses (`10.x`, `172.16–31.x`, `192.168.x`), private cloud project IDs,
  billing quotas, or private `gs://`/`s3://` bucket names. Use RFC-5737 test
  IPs (`192.0.2.0/24`), RFC-2606 domains (`*.example`), and generic paths or
  placeholder env vars (`$DATA_ROOT`, `$HOME`, `$WORK`, `$SLURM_HOST`,
  `/mnt/...`, `/tmp/...`) in tests, docs, and scripts.
- **Zero internal scratch or agent artifacts**: Never commit `.planning/`,
  `.claude/`, `dist/`, internal review logs, or AI/agent/model/wave branding.
- **Automated enforcement**: `./scripts/check_privacy.sh` runs in `make quality`
  and CI; do not bypass or weaken it.
