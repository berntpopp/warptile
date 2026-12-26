#!/usr/bin/env bash
# Several machines, each with a state directory of its own, on one gs:// store (fake_gcs.py). The
# results must equal those of a local store, whatever stops or delays one of the machines.
#
# usage: scripts/gcs/machines.sh path/to/warptile [first-port]
#
# A debug build is also stopped at every point at which a crash must leave recoverable data.
set -euo pipefail

warptile=$(realpath "$1")
port=${2:-4643}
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
finish() {
  stop_server
  rm -rf "$work"
}
trap finish EXIT
export GOOGLE_SKIP_SIGNATURE=true GOOGLE_ALLOW_HTTP=true WARPTILE_LEASE_SECONDS=2

serve() {
  stop_server
  python3 -I "$here/fake_gcs.py" --port "$port" "$@" &
  server=$!
  export GOOGLE_BASE_URL=http://127.0.0.1:$port
  for _ in $(seq 50); do
    python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" >/dev/null 2>&1 && break
    sleep 0.1
  done
  port=$((port + 1))
}

fail() {
  echo "FAILED: $*" >&2
  exit 1
}

for batch in 1 2 3 4 5 6; do
  python3 -I "$here/make_vcf.py" 6 120 "$batch" >"$work/$batch.vcf"
done

# Runs a command of machine $1 on the store $2.
on() {
  local machine=$1 store=$2 command=$3
  shift 3
  "$warptile" "$command" --store "$store" --local-state-dir "$work/$machine" \
    ${flags[@]+"${flags[@]}"} "$@"
}
add() { # machine store batch
  on "$1" "$2" ingest --input "$work/$3.vcf" --bulk-load --subject-id "$(($3 * 100))" \
    --callset-id "$(($3 * 100))" >/dev/null
}
refused() { # expected message, command...
  local expected=$1
  shift
  if "$@" >"$work/out" 2>&1; then
    fail "not refused: $*"
  fi
  grep -q "$expected" "$work/out" || fail "$* said: $(cat "$work/out")"
}
facts() { # machine store output
  on "$1" "$2" query --mode summary --contig chr1 --out "$3.tsv" >/dev/null
  on "$1" "$2" samples --out "$3.samples" >/dev/null
  on "$1" "$2" export --format vcf --output "$3.vcf" >/dev/null
  # Without the lines that say which command and which store it was.
  { grep -v '^##' "$3.vcf" | sed 's/\r$//'; } >"$3.body"
}
same() { # output output
  local part
  for part in tsv samples body; do
    cmp "$1.$part" "$2.$part" || fail "$1 and $2 differ"
  done
}
visible() { # machine store minimum batches...
  local out=$work/visible.$1.tsv minimum=$3
  on "$1" "$2" query --mode summary --contig chr1 --out "$out" >/dev/null
  shift 3
  python3 -I "$here/visible.py" "$out" "$minimum" "${@/#/$work/}"
}

flags=()
on local "$work/expected" init >/dev/null
for batch in 1 2 3 4; do add local "$work/expected" "$batch"; done
facts local "$work/expected" "$work/four"

# Names stay on the machine that has them.
serve
bucket=gs://bucket/copied
on a $bucket init >/dev/null
add a $bucket 1
test "$(visible reader $bucket 1 1.vcf)" = 1
refused "does not have the sample names" on reader $bucket samples
refused "does not have the sample names" add reader $bucket 2
test "$(visible a $bucket 1 1.vcf 2.vcf)" = 1
cp -r "$work/a" "$work/b"
add b $bucket 2
refused "another machine changed" on a $bucket samples
refused "another machine changed" add a $bucket 3
test "$(visible a $bucket 2 1.vcf 2.vcf 3.vcf)" = 2
for batch in 3 4; do
  rm -rf "$work/a"
  cp -r "$work/b" "$work/a"
  add a $bucket $batch
  rm -rf "$work/b"
  cp -r "$work/a" "$work/b"
done
facts b $bucket "$work/copied"
same "$work/four" "$work/copied"
# A copy of which a part is missing or from another time.
printf '{}' >"$work/b/warptile_meta/samples.json"
refused "are not those that belong to it" on b $bucket samples
refused "are not those that belong to it" add b $bucket 5
rm "$work/a/warptile_meta/alleles.wmeta"
facts a $bucket "$work/restored"
same "$work/four" "$work/restored"
# The machine that was last is lost.
rm -rf "$work/a" "$work/b/warptile_meta/samples.json"
refused "are not those that belong to it" add b $bucket 5
on b $bucket init --adopt-local-names >/dev/null
add b $bucket 5
test "$(visible b $bucket 5 1.vcf 2.vcf 3.vcf 4.vcf 5.vcf)" = 5
rm -rf "$work/b" "$work/reader"
echo "ok: machines that copy the names"

turns() { # label [server flags]
  local label=$1 bucket=gs://bucket/turns
  shift
  serve "$@"
  rm -rf "$work"/{a,b,reader}
  on a $bucket init --share-names >/dev/null
  add a $bucket 1
  add b $bucket 2
  visible reader $bucket 2 1.vcf 2.vcf 3.vcf >/dev/null
  add a $bucket 3
  add b $bucket 4
  facts reader $bucket "$work/$label"
  same "$work/four" "$work/$label"
  echo "ok: $label"
}
flags=(--plaintext)
turns by-turns
turns failed-requests --fail-rate 0.1
for seed in 1 2; do turns "lost-replies-$seed" --lose-rate 0.1 --seed "$seed"; done
# The keyring is never sent, so machines that share encrypted names need the same one.
flags=(--keyring "$work/keyring")
turns encrypted-names
flags=()
refused "keyring" on a gs://bucket/turns samples

# All at the same time, while a third machine reads.
flags=(--plaintext)
serve --latency-ms 3
rm -rf "$work"/{a,b,reader}
bucket=gs://bucket/busy
on a $bucket init --share-names >/dev/null
for batch in 1 3; do add a $bucket $batch; done &
first=$!
for batch in 2 4; do add b $bucket $batch; done &
second=$!
reads=0
while kill -0 $first 2>/dev/null || kill -0 $second 2>/dev/null; do
  visible reader $bucket 0 1.vcf 2.vcf 3.vcf 4.vcf >/dev/null || fail "a read while others write"
  reads=$((reads + 1))
done
wait $first
wait $second
facts reader $bucket "$work/busy"
same "$work/four" "$work/busy"
echo "ok: at the same time ($reads reads)"

# One that sleeps through its lease must not write any more.
serve --latency-ms 20
rm -rf "$work"/{a,b,reader}
bucket=gs://bucket/slept
on a $bucket init --share-names >/dev/null
add a $bucket 1
stopped=0
for delay in 0.1 0.2 0.3 0.4 0.5 0.6 0.8; do
  add a $bucket 2 2>"$work/slept" &
  sleeper=$!
  sleep "$delay"
  pid=$(pgrep -P $sleeper || echo $sleeper)
  kill -STOP $pid 2>/dev/null || true
  add b $bucket 3
  kill -CONT $pid 2>/dev/null || true
  wait $sleeper || stopped=$((stopped + 1))
  batches=$(visible reader $bucket 2 1.vcf 2.vcf 3.vcf)
  [[ $batches = 3 ]] || add a $bucket 2
  test "$(visible reader $bucket 3 1.vcf 2.vcf 3.vcf)" = 3
  for person in 2 3; do
    for i in 0 1 2 3 4 5; do on a $bucket delete --callset-id $((person * 100 + i)) >/dev/null; done
  done
  test "$(visible b $bucket 1 1.vcf 2.vcf 3.vcf)" = 1
  break
done
echo "ok: a machine that sleeps ($stopped stopped)"
