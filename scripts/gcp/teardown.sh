#!/usr/bin/env bash
# Tear down the Warptile Spot VM and clean up scratch GCS blobs (preserving reports/ by default).
set -euo pipefail

GCP_PROJECT="${GCP_PROJECT:-$(gcloud config get-value project 2>/dev/null || true)}"
if [[ -z "${GCP_PROJECT}" ]]; then
    echo "ERROR: Set GCP_PROJECT or configure gcloud project." >&2
    exit 1
fi

GCP_ZONE="${GCP_ZONE:-us-central1-a}"
GCS_BUCKET="${GCS_BUCKET:-warptile-bench-${GCP_PROJECT}}"
VM_NAME="${VM_NAME:-warptile-spot-bench}"
DELETE_BUCKET="${DELETE_BUCKET:-0}"

echo "=== Warptile GCP Teardown ==="
if gcloud compute instances describe "${VM_NAME}" --zone="${GCP_ZONE}" --project="${GCP_PROJECT}" >/dev/null 2>&1; then
    echo "Deleting Spot VM ${VM_NAME} in ${GCP_ZONE}..."
    gcloud compute instances delete "${VM_NAME}" \
        --zone="${GCP_ZONE}" \
        --project="${GCP_PROJECT}" \
        --quiet
else
    echo "Spot VM ${VM_NAME} already absent."
fi

if [[ "${DELETE_BUCKET}" == "1" ]]; then
    echo "Deleting entire bucket gs://${GCS_BUCKET}..."
    gcloud storage rm --recursive "gs://${GCS_BUCKET}" --project="${GCP_PROJECT}" --quiet || true
else
    echo "Removing scratch objects under gs://${GCS_BUCKET}/scratch/ (keeping reports/)..."
    gcloud storage rm --recursive "gs://${GCS_BUCKET}/scratch/**" --project="${GCP_PROJECT}" --quiet || true
fi

echo "Teardown complete."
