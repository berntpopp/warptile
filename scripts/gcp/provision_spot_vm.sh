#!/usr/bin/env bash
# Provision a co-located us-central1 GCS bucket + Spot VM for Warptile Tier A-D validation.
# Safety guardrails:
#   - Hypervisor-enforced --max-run-duration (default 180m) + --instance-termination-action=DELETE
#   - 7-day auto-expiry lifecycle policy on gs://<bucket>/scratch/
#   - GCE metadata-server ADC auth (no static JSON service-account keys)
set -euo pipefail

GCP_PROJECT="${GCP_PROJECT:-$(gcloud config get-value project 2>/dev/null || true)}"
if [[ -z "${GCP_PROJECT}" ]]; then
    echo "ERROR: Set GCP_PROJECT or run 'gcloud config set project <PROJECT_ID>' first." >&2
    exit 1
fi

GCP_REGION="${GCP_REGION:-us-central1}"
GCP_ZONE="${GCP_ZONE:-us-central1-a}"
GCS_BUCKET="${GCS_BUCKET:-warptile-bench-${GCP_PROJECT}}"
VM_NAME="${VM_NAME:-warptile-spot-bench}"
MACHINE_TYPE="${MACHINE_TYPE:-n2d-standard-16}"
BOOT_DISK_GB="${BOOT_DISK_GB:-100}"
MAX_RUNTIME_MIN="${MAX_RUNTIME_MIN:-180}"

echo "=== Warptile GCP Provisioning ==="
echo "  Project:       ${GCP_PROJECT}"
echo "  Region / Zone: ${GCP_REGION} / ${GCP_ZONE}"
echo "  Bucket:        gs://${GCS_BUCKET}"
echo "  Spot VM:       ${VM_NAME} (${MACHINE_TYPE}, max ${MAX_RUNTIME_MIN}m)"

echo "--- [1/3] Enabling required GCP APIs (compute, storage) ---"
gcloud services enable compute.googleapis.com storage.googleapis.com \
    --project="${GCP_PROJECT}" --quiet

echo "--- [2/3] Creating regional GCS bucket with 7-day scratch lifecycle ---"
if ! gcloud storage buckets describe "gs://${GCS_BUCKET}" --project="${GCP_PROJECT}" >/dev/null 2>&1; then
    gcloud storage buckets create "gs://${GCS_BUCKET}" \
        --project="${GCP_PROJECT}" \
        --location="${GCP_REGION}" \
        --uniform-bucket-level-access \
        --public-access-prevention
fi

LIFECYCLE_JSON="$(mktemp)"
trap 'rm -f "${LIFECYCLE_JSON}"' EXIT
cat > "${LIFECYCLE_JSON}" <<'EOF'
{
  "rule": [
    {
      "action": { "type": "Delete" },
      "condition": {
        "age": 7,
        "matchesPrefix": ["scratch/"]
      }
    }
  ]
}
EOF
gcloud storage buckets update "gs://${GCS_BUCKET}" \
    --lifecycle-file="${LIFECYCLE_JSON}" --project="${GCP_PROJECT}" --quiet

echo "--- [3/3] Launching Spot VM (${VM_NAME}) ---"
if gcloud compute instances describe "${VM_NAME}" --zone="${GCP_ZONE}" --project="${GCP_PROJECT}" >/dev/null 2>&1; then
    echo "VM ${VM_NAME} already exists in ${GCP_ZONE}."
else
    gcloud compute instances create "${VM_NAME}" \
        --project="${GCP_PROJECT}" \
        --zone="${GCP_ZONE}" \
        --machine-type="${MACHINE_TYPE}" \
        --provisioning-model=SPOT \
        --instance-termination-action=DELETE \
        --max-run-duration="${MAX_RUNTIME_MIN}m" \
        --image-family=ubuntu-2404-lts-amd64 \
        --image-project=ubuntu-os-cloud \
        --boot-disk-size="${BOOT_DISK_GB}GB" \
        --boot-disk-type=pd-ssd \
        --scopes=storage-rw,logging-write,monitoring-write \
        --metadata="warptile-bucket=gs://${GCS_BUCKET}"
fi

echo ""
echo "Spot VM ready. Next steps:"
echo "  1. Upload & execute the Tier A-D runner:"
echo "     gcloud compute ssh ${VM_NAME} --zone=${GCP_ZONE} --project=${GCP_PROJECT} -- \\"
echo "       'GCS_BUCKET=${GCS_BUCKET} bash -s' < scripts/gcp/run_tiers_a_to_d.sh"
echo "  2. Teardown immediately after completion:"
echo "     GCP_PROJECT=${GCP_PROJECT} GCS_BUCKET=${GCS_BUCKET} ./scripts/gcp/teardown.sh"
