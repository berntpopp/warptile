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

for batch in 1 2 3 4 5; do
  python3 -I "$here/make_vcf.py" 6 120 "$batch" >"$work/$batch.vcf"
done

# Runs a command of machine $1 on the store $2.
on() {
  local machine=$1 store=$2 command=$3
  shift 3
  "$warptile" "$command" --store "$store" --local-state-dir "$work/$machine" \
    ${flags[@]+"${flags[@]}"} "$@"
}
# The samples of the batches are in several files, one per 65,536 subjects.
add() { # machine store batch
  on "$1" "$2" ingest --input "$work/$3.vcf" --bulk-load --subject-id "$(($3 * 40000))" \
    --callset-id "$(($3 * 100))" --tag "cohort,batch$3" >/dev/null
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
refused "does not have the sample names" on reader $bucket export --format vcf \
  --output "$work/one.vcf" --samples B1S000
# While another command has the files of this machine, "no names" must not look like "nobody".
refused "being changed right now" flock "$work/reader/warptile_meta/.files.lock" \
  "$warptile" samples --store $bucket --local-state-dir "$work/reader"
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

# A store of an older release has no shared files. $1 gets the catalog and tiles of the store $2.
older() {
  local part
  for part in data catalog; do
    python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" --copy "bucket/$2/$part/" "bucket/$1/$part/"
  done
}
serve
rm -rf "$work"/{a,b,reader}
on a gs://bucket/new init >/dev/null
add a gs://bucket/new 1
add a gs://bucket/new 2
cp -r "$work/a" "$work/b"
rm "$work"/{a,b}/warptile_meta/.shared.json
older old new
bucket=gs://bucket/old
refused "does not have the list of alleles" on reader $bucket query --mode summary --contig chr1
test "$(visible a $bucket 2 1.vcf 2.vcf)" = 2
refused "are not complete" on reader $bucket compact
on elsewhere $bucket/2 init >/dev/null
add elsewhere $bucket/2 1
cp -r "$work/elsewhere/warptile_meta/"{alleles.wmeta,alleles} "$work/b/warptile_meta/"
refused "are not complete" on b $bucket compact
refused "are not complete" add b $bucket 3
[[ -z $(python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" "bucket/old/meta/(HEAD|files)") ]] ||
  fail "an incomplete list was published"
on a $bucket compact >/dev/null
add a $bucket 3
add a $bucket 4
facts a $bucket "$work/older"
same "$work/four" "$work/older"
test "$(visible reader $bucket 4 1.vcf 2.vcf 3.vcf 4.vcf)" = 4
echo "ok: a store of an older release"

# What leaves the machine does not name a person or an input file, unless this is asked for.
rm -rf "$work"/{a,b,reader}
bucket=gs://bucket/private
sed 's/^##contig/##bcftools_viewCommand=view Smith.vcf\n&/' "$work/1.vcf" >"$work/Smith.vcf"
printf 'chr1\t1\t99999\n' >"$work/Smith.bed"
printf 'CHROM\tPOS\tREF\tALT\tgene\n' >"$work/Smith.tsv"
grep -v '^#' "$work/1.vcf" | awk -F'\t' '$5 !~ /,/ {print $1"\t"$2"\t"$4"\t"$5"\tG1"}' >>"$work/Smith.tsv"
on a $bucket init >/dev/null
on a $bucket ingest --input "$work/Smith.vcf" --subject-id 40000 --label "Smith family" >/dev/null
on a $bucket regions --add "panel=$work/Smith.bed" >/dev/null
on a $bucket coverage --input "$work/Smith.bed" --targets --sample B1S001 >/dev/null
on a $bucket annotate --name genes --input "$work/Smith.tsv" >/dev/null
for text in Smith B1S0; do
  found=$(python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" --with $text | grep "^bucket/private/" || true)
  [[ -z $found ]] || fail "$text is in $found"
done
python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" bucket/private/meta/files >"$work/before"
on a $bucket delete --shred-subject 40001 >/dev/null
test "$(on a $bucket cleanup --dry-run | grep outdated_shared_files | tr -dc 0-9)" = 0
python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" bucket/private/meta/files >"$work/after"
# The coverage of the erased subject and the lists with its alleles.
test "$(comm -23 "$work/before" "$work/after" | wc -l)" -ge 3
echo "ok: names stay on the machine"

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
stopped=0
number=0
for delay in 0.05 0.15 0.25 0.35 0.45 0.55 0.65 0.8 1 1.2; do
  rm -rf "$work"/{a,b,reader}
  number=$((number + 1))
  bucket=gs://bucket/slept$number
  on a $bucket init --share-names >/dev/null
  add a $bucket 1
  add a $bucket 2 2>"$work/slept" &
  sleeper=$!
  sleep "$delay"
  pid=$(pgrep -P $sleeper || true)
  [[ -z $pid ]] || kill -STOP "$pid"
  add b $bucket 3 2>/dev/null
  [[ -z $pid ]] || kill -CONT "$pid"
  wait $sleeper || stopped=$((stopped + 1))
  batches=$(visible reader $bucket 2 1.vcf 2.vcf 3.vcf)
  [[ $batches = 3 ]] || add a $bucket 2
  add b $bucket 4
  facts reader $bucket "$work/slept"
  same "$work/four" "$work/slept"
done
[[ $stopped -gt 0 ]] || fail "no machine lost its lease"
echo "ok: a machine that sleeps ($stopped of $number stopped)"

# Objects that no head refers to, after everything a crash can leave behind.
leftovers() { # machine store
  on "$1" "$2" cleanup --dry-run | grep outdated_shared_files | tr -dc 0-9
}
if WARPTILE_TEST_CRASH_AT=1 "$warptile" init --store "$work/try" >/dev/null 2>&1; then
  echo "skipped: a crash at every point, which needs a debug build"
else
  serve
  # Stops a command of machine a at every point. Machine b goes on in its place, then machine a.
  crashes() { # label command...
    local label=$1 point=0 bucket
    shift
    while true; do
      point=$((point + 1))
      rm -rf "$work"/{a,b,reader}
      bucket=gs://bucket/$label$point
      cp -r "$work/a.$label" "$work/a"
      python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" --copy "bucket/$label/" "bucket/$label$point/"
      if WARPTILE_TEST_CRASH_AT=$point on a $bucket "$@" >/dev/null 2>&1; then
        break
      fi
      "after_$label" $bucket
    done
    echo "ok: $label stopped at each of $((point - 1)) points"
  }

  after_import() {
    local batches
    batches=$(visible reader "$1" 1 1.vcf 2.vcf 3.vcf)
    add b "$1" 3
    batches=$(visible reader "$1" 2 1.vcf 2.vcf 3.vcf)
    [[ $batches = 3 ]] || add a "$1" 2
    add b "$1" 4
    facts reader "$1" "$work/crashed"
    same "$work/four" "$work/crashed"
    on b "$1" cleanup >/dev/null
    test "$(leftovers b "$1")" = 0
  }
  rm -rf "$work"/{a,b,reader}
  on a gs://bucket/import init --share-names >/dev/null
  add a gs://bucket/import 1
  mv "$work/a" "$work/a.import"
  crashes import ingest --input "$work/2.vcf" --bulk-load --subject-id 80000 --callset-id 200 \
    --tag cohort,batch2

  # An erasure that one machine began is finished by another one that has the names.
  on local2 "$work/erased" init >/dev/null
  for batch in 1 2; do add local2 "$work/erased" $batch; done
  on local2 "$work/erased" delete --shred-subject 40001 >/dev/null
  facts local2 "$work/erased" "$work/without"
  after_erasure() {
    # Nothing in between is shown: it is all there, or refused.
    if on reader "$1" query --mode summary --contig chr1 --out "$work/during" >"$work/out" 2>&1; then
      cmp -s "$work/during" "$work/with.tsv" || cmp "$work/during" "$work/without.tsv" ||
        fail "a read during an erasure showed something in between"
    else
      grep -q "erasure" "$work/out" || fail "a read said: $(cat "$work/out")"
    fi
    on b "$1" compact >/dev/null 2>&1
    on b "$1" delete --shred-subject 40001 >/dev/null
    facts b "$1" "$work/crashed"
    same "$work/without" "$work/crashed"
    test "$(leftovers b "$1")" = 0
    [[ -z $(python3 -I "$here/objects.py" "$GOOGLE_BASE_URL" --with B1S001 | grep "^${1#gs://}/meta") ]] ||
      fail "the name of an erased person is in the bucket"
  }
  rm -rf "$work"/{a,b,reader}
  on a gs://bucket/erasure init --share-names >/dev/null
  for batch in 1 2; do add a gs://bucket/erasure $batch; done
  facts a gs://bucket/erasure "$work/with"
  mv "$work/a" "$work/a.erasure"
  crashes erasure delete --shred-subject 40001
fi
