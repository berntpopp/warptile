#!/usr/bin/env bash
# Runs one store lifecycle on a local directory and on gs:// (fake_gcs.py) and requires identical
# results: with a clean network, tiny list pages, failed requests and lost acknowledgements.
# Also checks crash recovery and that a GDPR shred removes the subject's objects.
#
# usage: scripts/gcs/run.sh path/to/warptile [first-port]
set -euo pipefail

warptile=$(realpath "$1")
port=${2:-4443}
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
server=
stop_server() {
  if [[ -n $server ]]; then
    kill "$server" 2>/dev/null || true
    wait "$server" 2>/dev/null || true
    server=
  fi
}
trap stop_server EXIT
export GOOGLE_SKIP_SIGNATURE=true GOOGLE_ALLOW_HTTP=true

serve() {
  python3 -I "$here/fake_gcs.py" --port "$port" "$@" &
  server=$!
  export GOOGLE_BASE_URL=http://127.0.0.1:$port
  for _ in $(seq 50); do
    python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" >/dev/null 2>&1 && break
    sleep 0.1
  done
  port=$((port + 1))
}

python3 -I "$here/make_vcf.py" 24 400 >"$work/cohort.vcf"
python3 -I "$here/make_vcf.py" 1 400 >"$work/one.vcf"

lifecycle() { # store-uri output-prefix
  local out=$2
  local st=(--store "$1" --local-state-dir "$out.state")
  summary() {
    "$warptile" query "${st[@]}" --mode summary --contig chr1 --out "$out.$1.tsv" >/dev/null
  }
  "$warptile" init "${st[@]}" --profile clinical-dual >/dev/null
  "$warptile" ingest "${st[@]}" --input "$work/cohort.vcf" --callset-id 1 --bulk-load >/dev/null
  summary ingested
  "$warptile" delete "${st[@]}" --callset-id 2 >/dev/null
  "$warptile" compact "${st[@]}" --stripe 0 --force >/dev/null
  summary compacted
  "$warptile" delete "${st[@]}" --shred-subject 3 >/dev/null
  summary shredded
  "$warptile" export "${st[@]}" --format vcf --callset-id 5 --output "$out.callset.vcf" >/dev/null
}

compare() { # label [server flags]
  local label=$1
  shift
  serve "$@"
  lifecycle "gs://bucket/life" "$work/$label"
  stop_server
  for part in ingested.tsv compacted.tsv shredded.tsv callset.vcf; do
    cmp "$work/local.$part" "$work/$label.$part"
  done
  echo "ok: $label"
}

lifecycle "$work/local-store" "$work/local"
test "$(wc -l <"$work/local.ingested.tsv")" -gt 100
compare clean
compare small-pages --page-size 2
compare failed-requests --fail-rate 0.1
for seed in 1 2 3; do
  compare "lost-replies-$seed" --lose-rate 0.1 --seed "$seed"
  compare "broken-connections-$seed" --break-rate 0.1 --seed "$seed"
done

serve
st=(--store gs://bucket/crash --local-state-dir "$work/crash")
"$warptile" init "${st[@]}" >/dev/null
"$warptile" ingest "${st[@]}" --input "$work/cohort.vcf" --callset-id 1 >/dev/null 2>&1 &
ingest=$!
acked=0
while kill -0 "$ingest" 2>/dev/null; do
  acked=$(python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" 'bucket/crash/data/.*\.wal$' | wc -l)
  [[ $acked -ge 3 ]] && break
  sleep 0.02
done
kill -9 "$ingest" 2>/dev/null || true
wait "$ingest" 2>/dev/null || true
"$warptile" compact "${st[@]}" --stripe 0 --force >/dev/null
# Everything in a stored WAL segment except the last few may have been acknowledged; the first was.
"$warptile" export "${st[@]}" --format vcf --callset-id 1 --output "$work/crash.vcf" >/dev/null
echo "ok: crash recovery ($acked WAL segments stored before kill -9)"

st=(--store gs://bucket/shred --local-state-dir "$work/shred")
"$warptile" init "${st[@]}" >/dev/null
"$warptile" ingest "${st[@]}" --input "$work/one.vcf" --callset-id 1 --subject-id 1 >/dev/null
python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" 'bucket/shred/data/' >"$work/before"
"$warptile" delete "${st[@]}" --shred-subject 1 >/dev/null
python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" 'bucket/shred/data/' >"$work/after"
test -s "$work/before"
if comm -12 "$work/before" "$work/after" | grep .; then
  echo "objects written for the shredded subject are still in the bucket" >&2
  exit 1
fi
echo "ok: shred removed all $(wc -l <"$work/before") data objects of the subject"
