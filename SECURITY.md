# Security Policy

Warptile stores and queries sensitive human genomic data. We take security,
cryptographic integrity, and clinical data privacy seriously and appreciate
responsible disclosure.

## Supported Versions

Security fixes are released for the latest minor series only:

| Version | Supported          |
| ------- | ------------------ |
| 0.5.x   | :white_check_mark: |
| < 0.5   | :x:                |

## Reporting a Vulnerability

Please report security vulnerabilities privately through **GitHub Private
Vulnerability Reporting** (available once enabled on the public repository):

- https://github.com/berntpopp/warptile/security/advisories/new

If GitHub Private Vulnerability Reporting is unavailable, send a private report
directly to the maintainer at `maintainer@example.invalid`. Do **not** open a public
issue, public discussion, or public pull request describing an undisclosed
security vulnerability.

### What to Include

- The affected Warptile version (`warptile --version` or commit SHA) and crate.
- The component, command, or binary format involved.
- Clear reproduction steps using **minimal synthetic inputs only**.
- Impact assessment (e.g., confidentiality, integrity, denial of service,
  access-control bypass, or information disclosure).

### Response and Fix Workflow

We aim to acknowledge private reports promptly, investigate root cause and
severity, and coordinate a fix and advisory publication before public
disclosure. If you wish to submit a patch, use the temporary private fork
created by the GitHub Security Advisory rather than a public pull request.

## Security and Clinical Data Scope

Reports affecting any of the following areas are explicitly in scope:

- **Envelope encryption and Crypt4GH**: `WARPENC1` segmented AEAD
  (`ChaCha20-Poly1305`), AAD binding, GA4GH Crypt4GH (`.c4gh`) envelope
  handling, and nonce/key reuse or authentication bypasses.
- **KMS and DEK handling**: Keyring wrapping/unwrapping, per-stripe DEK
  isolation, `0600` key-file permissions, key zeroization, and credential
  leakage in logs or run records.
- **Untrusted input decode bounds**: Memory exhaustion, integer overflow,
  unchecked allocation, or parser panics when decoding hostile or malformed
  VCF, gVCF, BCF, PGEN, BGEN, VG `.gbz`, rGFA/GAF/PAF, `WLOC`, `WHPG`, `.warp`,
  `.wtl`, or remote HTTP/object-store range payloads.
- **SQL read-only sandboxing and HTTP serving**: Sandbox escapes, unintended
  filesystem reads/writes, or arbitrary code execution in `warptile sql`
  (DataFusion), as well as DUO RBAC, bearer-token validation, and k-anonymity
  suppression in `warptile serve --beacon-v2`.
- **GDPR erasure and cryptographic shredding**: Incomplete key destruction,
  residual plaintext leakage in headers/manifests/sidecars/caches, or path
  redaction failures in exported run records.

## Clinical Data Rule (Zero Patient Data)

**Never** attach real patient VCF/BCF/PGEN/BGEN files, clinical sample IDs,
pedigree identifiers, or patient phenotypes to security advisories, GitHub
issues, or pull requests — even in private reports. Always construct minimal,
fully synthetic inputs to reproduce an issue.
