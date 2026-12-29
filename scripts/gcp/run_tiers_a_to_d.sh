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

echo "=== [2/5] Tier A: Multi-Omic Real Open-Data Slices (GIAB HG002/003/004, PureTarget, HPRC R2) ==="
TIER_A_STORE="gs://${GCS_BUCKET}/scratch/tier-a-${RUN_ID}"
TIER_A_STATE="${WORK_DIR}/state-tier-a"
CHECKSUM_MANIFEST="${REPORT_DIR}/tier_a_checksums.sha256"
: > "${CHECKSUM_MANIFEST}"
"${WARPTILE}" init --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" --coord-system GRCh38 > "${REPORT_DIR}/tier_a_init.json"

# Stream real GIAB Ashkenazim Trio (HG002 son, HG003 father, HG004 mother) NIST v4.2.1 GRCh38
# clinical region chr20:10000000-10500000 directly via tabix/bcftools (never fake 1000G chr20).
GIAB_BASE="${GIAB_BASE:-https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio}"
GIAB_REGION="${GIAB_REGION:-chr20:10000000-10500000}"
declare -A GIAB_TRIO_URLS=(
    [HG002]="${GIAB_BASE}/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    [HG003]="${GIAB_BASE}/HG003_NA24149_father/NISTv4.2.1/GRCh38/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    [HG004]="${GIAB_BASE}/HG004_NA24143_mother/NISTv4.2.1/GRCh38/HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
)
declare -A GIAB_SUBJ_IDS=( [HG002]=1 [HG003]=2 [HG004]=3 )
GIAB_OK=1
for sample in HG002 HG003 HG004; do
    url="${GIAB_TRIO_URLS[$sample]}"
    out_vcf="${WORK_DIR}/${sample}_giab_slice.vcf.gz"
    if bcftools view -r "${GIAB_REGION}" "${url}" -Oz -o "${out_vcf}" 2>/dev/null; then
        tabix -f -p vcf "${out_vcf}"
        sha256sum "${out_vcf}" >> "${CHECKSUM_MANIFEST}"
        "${WARPTILE}" ingest --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" \
            --input "${out_vcf}" --subject-id "${GIAB_SUBJ_IDS[$sample]}" --modality hifi-wgs \
            > "${REPORT_DIR}/tier_a_ingest_${sample}.json"
    else
        GIAB_OK=0
        echo "NOTE: GIAB ${sample} slice unavailable at ${url}." | tee -a "${REPORT_DIR}/tier_a_note.txt"
    fi
done

# Optional PacBio PureTarget Coriell TR/Methylation open-data clinical-region slice.
PURETARGET_TRGT_VCF_URL="${PURETARGET_TRGT_VCF_URL:-https://downloads.pacbcloud.com/public/dataset/PureTarget_2024/trgt/HG002.trgt.vcf.gz}"
if curl -fsI "${PURETARGET_TRGT_VCF_URL}" >/dev/null 2>&1; then
    bcftools view -r chr9:69035000-69040000,chrX:147910000-147915000 "${PURETARGET_TRGT_VCF_URL}" \
        -Oz -o "${WORK_DIR}/puretarget_tr_slice.vcf.gz"
    sha256sum "${WORK_DIR}/puretarget_tr_slice.vcf.gz" >> "${CHECKSUM_MANIFEST}"
    "${WARPTILE}" tr ingest --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" \
        --input "${WORK_DIR}/puretarget_tr_slice.vcf.gz" > "${REPORT_DIR}/tier_a_puretarget_tr.json"
else
    echo "NOTE: PureTarget TRGT URL unavailable (${PURETARGET_TRGT_VCF_URL}); skipped." | tee -a "${REPORT_DIR}/tier_a_note.txt"
fi

# Optional HPRC Release 2 .gbz pangenome graph validation (checksummed).
HPRC_R2_GBZ_URL="${HPRC_R2_GBZ_URL:-https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/hprc-v2.0-mc-grch38.gbz}"
if [[ "${RUN_HPRC_GBZ:-0}" == "1" ]] && curl -fsI "${HPRC_R2_GBZ_URL}" >/dev/null 2>&1; then
    curl -fsSL "${HPRC_R2_GBZ_URL}" -o "${WORK_DIR}/hprc_r2.gbz"
    sha256sum "${WORK_DIR}/hprc_r2.gbz" >> "${CHECKSUM_MANIFEST}"
    "${WARPTILE}" gbz inspect --input "${WORK_DIR}/hprc_r2.gbz" > "${REPORT_DIR}/tier_a_hprc_gbz.json"
fi

"${WARPTILE}" info --store "${TIER_A_STORE}" --local-state-dir "${TIER_A_STATE}" > "${REPORT_DIR}/tier_a_inspect.json"

echo "=== [3/5] Tier B: Cohort Export & Real C++ plink2 --pfile --validate ==="
if [[ "${GIAB_OK}" == "1" ]]; then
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
