# Criterion Benchmarks & Google Cloud Storage (`gs://`) Validation

Companion to [README.md](../README.md).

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
