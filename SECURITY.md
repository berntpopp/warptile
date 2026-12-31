# Security Policy

## Supported versions

Only the latest minor release receives security fixes. If you use an older release, upgrade.

## Reporting a vulnerability

[Report vulnerabilities privately on GitHub](https://github.com/berntpopp/warptile/security/advisories/new).
Only the maintainers can read your report. Do **not** open a public issue, discussion, or pull
request.

**Never send patient data, even in a private report.** This includes real VCF, BCF, PGEN, or BGEN
files, sample IDs, pedigrees, and clinical phenotypes. Reproduce the problem with small synthetic
files.

Please include:

- the output of `warptile --version` (or commit SHA)
- the command, component, or file format affected
- steps to reproduce the problem
- the security impact

We will confirm receipt, investigate, and coordinate a fix and publication date before public
disclosure. To propose a patch, use the private fork created by GitHub for the advisory.

## Scope

Examples of issues to report:

- **Encryption**: Flaws in capsule encryption (`ChaCha20-Poly1305`) or Crypt4GH handling, such as
  reused keys or nonces, or undetected tampering.
- **Key management**: Wrong permissions on key files, keys remaining in memory, KMS wrapping flaws,
  or credentials leaked into logs or run records.
- **Malformed input**: Crashes, integer overflow, or excessive memory use when reading variant,
  assembly, graph, or Warptile files, including from remote storage.
- **SQL and Beacon**: `warptile sql` modifying data, reading other files, or running code; or
  `warptile serve --beacon-v2` bypassing tokens, DUO consent rules, or `--min-count` suppression.
- **Erasure**: Data or keys of an erased subject remaining in the store, its caches, or its
  metadata, or unredacted local paths in run records.

Per-sample capsules (`.warp`) and repeat or methylation tracks are encrypted by default, and
coverage, dosages, and `--share-names` metadata are encrypted when uploaded to `gs://`. Cohort
genotype tiles (`.wtl`), the local sample table, and local coverage and dosage files are not
encrypted; protect the store with filesystem permissions or disk encryption.

## Intended use

Warptile is research software. It is not a medical device and is not certified for clinical
diagnostic use. Its outputs must not be used for patient care without independent validation in an
accredited setting.
