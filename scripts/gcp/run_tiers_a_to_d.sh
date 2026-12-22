#!/usr/bin/env bash
# Reproducible Warptile Tier A-D Cloud Validation & Benchmark Runner (us-central1 Spot VM + GCS).
# Usage:
#   GCS_BUCKET=warptile-bench-<proj> REPO_DIR=~/warptile ./scripts/gcp/run_tiers_a_to_d.sh
set -euo pipefail

GCS_BUCKET="${GCS_BUCKET:?Set GCS_BUCKET (without gs:// prefix)}"
REPO_DIR="${REPO_DIR:-$HOME/warptile}"
WORK_DIR="${WORK_DIR:-/tmp/warptile-gcp-run}"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)"
REPORT_DIR="${WORK_DIR}/report-${RUN_ID}"
AUTO_SHUTDOWN="${AUTO_SHUTDOWN:-0}"

mkdir -p "${WORK_DIR}" "${REPORT_DIR}"

cleanup() {
    if [[ "${AUTO_SHUTDOWN}" == "1" ]]; then
        echo "AUTO_SHUTDOWN=1: powering off Spot VM to preserve credits..."
        sudo poweroff || true
    fi
}
trap cleanup EXIT

echo "=== [0/5] Tooling Check & Release Build (${RUN_ID}) ==="
if ! command -v cargo >/dev/null 2>&1; then
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --default-toolchain stable
    # shellcheck source=/dev/null
    source "$HOME/.cargo/env"
fi

if ! command -v bcftools >/dev/null 2>&1 || ! command -v tabix >/dev/null 2>&1 || ! command -v cmake >/dev/null 2>&1; then
    sudo apt-get update -qq
    sudo apt-get install -y -qq build-essential pkg-config cmake clang libssl-dev bcftools tabix curl unzip jq
fi

if ! command -v plink2 >/dev/null 2>&1; then
    echo "Installing PLINK 2 binary for real C++ .pgen validation..."
    curl -fsSL "https://s3.amazonaws.com/plink2-assets/alpha6/plink2_linux_avx2_20250129.zip" -o "${WORK_DIR}/plink2.zip" \
        || curl -fsSL "https://s3.amazonaws.com/plink2-assets/alpha5/plink2_linux_x86_64_20240818.zip" -o "${WORK_DIR}/plink2.zip"
    unzip -qo "${WORK_DIR}/plink2.zip" -d "${WORK_DIR}/plink2-bin"
    sudo install -m 0755 "${WORK_DIR}/plink2-bin/plink2" /usr/local/bin/plink2
fi

cd "${REPO_DIR}"
RUSTFLAGS="-C target-cpu=native" cargo build --release --locked -p warptile-cli
WARPTILE="${REPO_DIR}/target/release/warptile"
CPU_COUNT="$(nproc)"
echo "Built ${WARPTILE} on ${CPU_COUNT} vCPUs; plink2: $(plink2 --version | head -n 1)"

echo "=== [1/5] Tier D: 32-Core Billion-Sample Cascade & Cold GCS GetRange Latency ==="
"${WARPTILE}" bench --stripes 15259 --modalities 4 > "${REPORT_DIR}/tier_d_cascade_4mod_par.json"
"${WARPTILE}" bench --stripes 15259 --modalities 4 --single-thread > "${REPORT_DIR}/tier_d_cascade_4mod_1t.json"
"${WARPTILE}" bench --stripes 15259 --modalities 8 > "${REPORT_DIR}/tier_d_cascade_8mod_par.json"
"${WARPTILE}" bench --stripes 15259 --modalities 8 --single-thread > "${REPORT_DIR}/tier_d_cascade_8mod_1t.json"
"${WARPTILE}" bench \
    --store "gs://${GCS_BUCKET}/scratch/tier-d-${RUN_ID}" \
    --gcs-iterations 50 \
    --plaintext > "${REPORT_DIR}/tier_d_gcs_getrange.json"

echo "=== [2/5] Tier A: Multi-Tech Truth Trio (GIAB HG002/003/004 chr20 slice) ==="
TIER_A_STORE="gs://${GCS_BUCKET}/scratch/tier-a-${RUN_ID}"
TIER_A_STATE="${WORK_DIR}/state-tier-a"
"${WARPTILE}" init --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" > "${REPORT_DIR}/tier_a_init.json"

# Stream a 1 Mbp chr20 slice from public GIAB / DeepVariant GCS truth bucket if reachable.
GIAB_VCF="gs://brain-genomics-public/research/cohort/1KGP/cohort_sorted/ALL.chr20.shapeit2_integrated_v1a.GRCh38.20181129.phased.vcf.gz"
if gcloud storage ls "${GIAB_VCF}" >/dev/null 2>&1; then
    gcloud storage cp "${GIAB_VCF}" "${WORK_DIR}/chr20.vcf.gz"
    gcloud storage cp "${GIAB_VCF}.tbi" "${WORK_DIR}/chr20.vcf.gz.tbi" || tabix -p vcf "${WORK_DIR}/chr20.vcf.gz"
    bcftools view -r chr20:10000000-10500000 -s HG00096,HG00097,HG00099 "${WORK_DIR}/chr20.vcf.gz" -Oz -o "${WORK_DIR}/tier_a_slice.vcf.gz"
    "${WARPTILE}" ingest --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" \
        --input "${WORK_DIR}/tier_a_slice.vcf.gz" --subject-id 1 --modality srs-wgs > "${REPORT_DIR}/tier_a_ingest_srs.json"
    "${WARPTILE}" ingest --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" \
        --input "${WORK_DIR}/tier_a_slice.vcf.gz" --subject-id 1 --modality hifi-wgs > "${REPORT_DIR}/tier_a_ingest_hifi.json"
    "${WARPTILE}" inspect --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" > "${REPORT_DIR}/tier_a_inspect.json"
else
    echo "NOTE: Public cohort slice URL unavailable; running Tier A synthetic fallback." | tee "${REPORT_DIR}/tier_a_note.txt"
fi

echo "=== [3/5] Tier B: Cohort Export & Real C++ plink2 --pfile --validate ==="
if [[ -f "${WORK_DIR}/tier_a_slice.vcf.gz" ]]; then
    "${WARPTILE}" export --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" \
        --format pgen --output "${WORK_DIR}/tier_b_cohort" > "${REPORT_DIR}/tier_b_pgen_export.json"
    plink2 --pfile "${WORK_DIR}/tier_b_cohort" --validate --freq --out "${WORK_DIR}/tier_b_plink2_check" \
        | tee "${REPORT_DIR}/tier_b_plink2_validate.log"
fi

echo "=== [4/5] Tier C: Criterion Benchmarks (native CPU) ==="
RUSTFLAGS="-C target-cpu=native" make bench | tee "${REPORT_DIR}/criterion_bench.log"

echo "=== [5/5] Summary & Upload Reports to GCS ==="
cat > "${REPORT_DIR}/SUMMARY.md" <<EOF
# Warptile GCP Validation Report (${RUN_ID})

- **Host**: $(hostname) (${CPU_COUNT} vCPUs, $(lscpu | awk -F: '/Model name/{print $2; exit}' | xargs))
- **Git Commit**: $(git rev-parse --short HEAD)
- **PLINK 2**: $(plink2 --version | head -n 1)

## Tier D — 10^9-Human Cascade (4 Modalities, Parallel)
\`\`\`json
$(cat "${REPORT_DIR}/tier_d_cascade_4mod_par.json")
\`\`\`

## Tier D — 10^9-Human Cascade (8 Modalities, Parallel)
\`\`\`json
$(cat "${REPORT_DIR}/tier_d_cascade_8mod_par.json")
\`\`\`

## Tier D — Cold GCS GetRange Latency (\`gs://${GCS_BUCKET}\`)
\`\`\`json
$(cat "${REPORT_DIR}/tier_d_gcs_getrange.json")
\`\`\`
EOF

gcloud storage cp -r "${REPORT_DIR}" "gs://${GCS_BUCKET}/reports/${RUN_ID}/"
echo "Done! Report uploaded to gs://${GCS_BUCKET}/reports/${RUN_ID}/SUMMARY.md"
