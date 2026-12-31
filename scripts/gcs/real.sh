#!/usr/bin/env bash
# The checks of run.sh and machines.sh on a real bucket. The results must equal those of a local store.
#
# usage: scripts/gcs/real.sh PART path/to/warptile gs://bucket/new-prefix
#
# PART  alone    lifecycle, encryption, many small changes, erased objects
#       crashes  an import and an erasure stopped at every point; needs a debug build
#       first    the first of two machines, which run at the same time with the same prefix
#       second   the other one
#       hour     an import and an export that take longer than a sign-in lasts (65 minutes)
# Needs gcloud. Leaves its objects in the bucket.
set -euo pipefail

part=$1
warptile=$(realpath "$2")
bucket=${3%/}
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
flags=(--plaintext)

fail() {
  echo "FAILED: $*" >&2
  exit 1
}
passed() { echo "ok: $* (${SECONDS} s)"; }

# Runs a command of machine $1 on the store $2.
on() {
  local machine=$1 store=$2 command=$3
  shift 3
  "$warptile" "$command" --store "$store" --local-state-dir "$work/$machine" \
    ${flags[@]+"${flags[@]}"} "$@"
}
add() { # machine store batch
  on "$1" "$2" ingest --input "$work/$3.vcf" --bulk-load --subject-id "$(($3 * 40000))" \
    --callset-id "$(($3 * 100))" >/dev/null
}
facts() { # machine store output
  on "$1" "$2" query --mode summary --contig chr1 --out "$3.tsv" >/dev/null
  on "$1" "$2" samples --out "$3.samples" >/dev/null
  on "$1" "$2" export --format vcf --output "$3.vcf" >/dev/null
  { grep -v '^##' "$3.vcf" | sed 's/\r$//'; } >"$3.body"
}
same() { # output output
  local kind
  for kind in tsv samples body; do
    cmp "$1.$kind" "$2.$kind" || fail "$1 and $2 differ"
  done
}
visible() { # machine store minimum
  local out=$work/visible.$1.tsv
  on "$1" "$2" query --mode summary --contig chr1 --out "$out" >/dev/null
  python3 -I "$here/visible.py" "$out" "$3" "$work"/{1,2,3,4}.vcf
}
objects() { gcloud storage ls "$1/**" 2>/dev/null | sort; }

# Two machines wait for each other with empty objects.
mark() { gcloud storage cp -q - "$bucket/marks/$1" </dev/null 2>/dev/null; }
await() {
  local end=$((SECONDS + 900))
  until gcloud storage ls "$bucket/marks/$1" >/dev/null 2>&1; do
    [[ $SECONDS -lt $end ]] || fail "the other machine did not reach $1"
    sleep 1
  done
}

for batch in 1 2 3 4; do
  python3 -I "$here/make_vcf.py" 6 120 "$batch" >"$work/$batch.vcf"
done
on local "$work/expected" init >/dev/null
for batch in 1 2 3 4; do add local "$work/expected" "$batch"; done
facts local "$work/expected" "$work/four"

lifecycle() { # store machine
  local step out=$work/life.$2
  on "$2" "$1" init --profile clinical-dual >/dev/null
  add "$2" "$1" 1
  add "$2" "$1" 2
  facts "$2" "$1" "$out.1"
  on "$2" "$1" delete --callset-id 101 >/dev/null
  on "$2" "$1" compact --force >/dev/null
  facts "$2" "$1" "$out.2"
  on "$2" "$1" delete --shred-subject 80001 >/dev/null
  facts "$2" "$1" "$out.3"
  for step in 3 4; do
    on "$2" "$1" ingest --input "$work/$step.vcf" --subject-id "$((step * 40000))" \
      --callset-id "$((step * 100))" >/dev/null
  done
  on "$2" "$1" compact --force >/dev/null
  facts "$2" "$1" "$out.4"
}

alone() {
  local step
  lifecycle "$work/life" disk
  lifecycle "$bucket/life" cloud
  for step in 1 2 3 4; do same "$work/life.disk.$step" "$work/life.cloud.$step"; done
  passed "import, delete, compact, erase and export as on the disk"

  flags=(--keyring "$work/keyring")
  lifecycle "$bucket/encrypted" secret
  for step in 1 2 3 4; do same "$work/life.disk.$step" "$work/life.secret.$step"; done
  flags=(--plaintext)
  passed "the same with encryption"

  # More changes of the one head object than the bucket takes in a second.
  printf 'chr1\t1\t99999\n' >"$work/panel.bed"
  on many "$bucket/many" init >/dev/null
  add many "$bucket/many" 1
  for step in $(seq 25); do
    on many "$bucket/many" regions --add "set$step=$work/panel.bed" >/dev/null
  done
  [[ $(visible many "$bucket/many" 1) = 1 ]] || fail "many small changes"
  [[ $(on many "$bucket/many" regions --json | grep -o '"set[0-9]*"' | sort -u | wc -l) = 25 ]] ||
    fail "not all of 25 changes are there"
  passed "25 changes right after each other"

  on erased "$bucket/erased" init >/dev/null
  python3 -I "$here/make_vcf.py" 1 400 >"$work/one.vcf"
  on erased "$bucket/erased" ingest --input "$work/one.vcf" --subject-id 1 >/dev/null
  objects "$bucket/erased/data" >"$work/before"
  on erased "$bucket/erased" delete --shred-subject 1 >/dev/null
  objects "$bucket/erased/data" >"$work/after"
  [[ -s $work/before ]] || fail "no objects before the erasure"
  [[ -z $(comm -12 "$work/before" "$work/after") ]] || fail "objects of an erased person are listed"
  passed "none of the $(wc -l <"$work/before") data objects of an erased person is listed"
}

# Stops a command of machine a at one point; machine b goes on in its place.
crash() { # kind point
  local store=$bucket/$1$2 a=a$1$2 b=b$1$2 out=$work/crash.$1$2 batches
  on "$a" "$store" init --share-names >/dev/null
  add "$a" "$store" 1
  if [[ $1 = import ]]; then
    if WARPTILE_TEST_CRASH_AT=$2 add "$a" "$store" 2 2>/dev/null; then echo end; return; fi
    batches=$(visible "$b" "$store" 1)
    add "$b" "$store" 3
    batches=$(visible "$b" "$store" 2)
    [[ $batches = 3 ]] || add "$a" "$store" 2
    add "$b" "$store" 4
    facts "$b" "$store" "$out"
    same "$work/four" "$out"
  else
    add "$a" "$store" 2
    if WARPTILE_TEST_CRASH_AT=$2 on "$a" "$store" delete --shred-subject 40001 >/dev/null 2>&1; then
      echo end
      return
    fi
    on "$b" "$store" compact >/dev/null 2>&1 || true
    on "$b" "$store" delete --shred-subject 40001 >/dev/null
    facts "$b" "$store" "$out"
    same "$work/without" "$out"
  fi
  echo stopped
}
crashes() {
  local kind point
  on local2 "$work/erased" init >/dev/null
  for point in 1 2; do add local2 "$work/erased" $point; done
  on local2 "$work/erased" delete --shred-subject 40001 >/dev/null
  facts local2 "$work/erased" "$work/without"
  export WARPTILE_LEASE_SECONDS=5
  for kind in import erasure; do
    point=0
    while [[ $(cat "$work"/point.$kind.* 2>/dev/null | grep -c end) = 0 ]]; do
      for _ in 1 2 3 4 5 6; do
        point=$((point + 1))
        crash $kind $point >"$work/point.$kind.$point" 2>"$work/error.$kind.$point" &
      done
      wait
    done
    # What was started must have ended one way or the other.
    for point in "$work"/point.$kind.*; do
      grep -q "end\|stopped" "$point" || fail "$point: $(cat "${point/point./error.}")"
    done
    passed "$kind stopped at each of $(cat "$work"/point.$kind.* | grep -c stopped) points"
  done
}

machines() { # first|second
  local me=$1 store=$bucket/turns batch reads=0 writer delay number=0 stopped=0 sleeper
  local mine=(1 3)
  [[ $me = first ]] || mine=(2 4)
  if [[ $me = first ]]; then
    on $me "$store" init --share-names >/dev/null
    on busy "$bucket/busy" init --share-names >/dev/null
  fi
  for batch in "${mine[@]}"; do
    [[ $batch = 1 ]] || await turn$((batch - 1))
    add $me "$store" "$batch"
    mark turn"$batch"
  done
  await turn4
  facts $me "$store" "$work/turns"
  same "$work/four" "$work/turns"
  passed "$me: by turns"

  mark ready.$me
  await ready.first
  await ready.second
  store=$bucket/busy
  for batch in "${mine[@]}"; do add busy "$store" "$batch"; done &
  writer=$!
  while kill -0 $writer 2>/dev/null; do
    visible watcher "$store" 0 >/dev/null || fail "a read while others write"
    reads=$((reads + 1))
  done
  wait $writer
  mark busy.$me
  await busy.first
  await busy.second
  facts busy "$store" "$work/busy"
  same "$work/four" "$work/busy"
  passed "$me: at the same time, $reads reads"

  # The first one is stopped during an import for longer than its lease, then goes on.
  export WARPTILE_LEASE_SECONDS=5
  for delay in 0.1 0.3 0.5 0.7 0.9 1.2; do
    number=$((number + 1))
    store=$bucket/slept$number
    if [[ $me = first ]]; then
      on $me$number "$store" init --share-names >/dev/null
      add $me$number "$store" 1
      "$warptile" ingest --store "$store" --local-state-dir "$work/$me$number" \
        "${flags[@]}" --input "$work/2.vcf" --bulk-load --subject-id 80000 --callset-id 200 \
        >/dev/null 2>"$work/slept" &
      sleeper=$!
      sleep "$delay"
      kill -STOP $sleeper 2>/dev/null || true
      mark asleep$number
      await passed$number
      kill -CONT $sleeper 2>/dev/null || true
      wait $sleeper || stopped=$((stopped + 1))
      [[ $(visible reader$number "$store" 2) = 3 ]] || add $me$number "$store" 2
      mark awake$number
      await end$number
    else
      await asleep$number
      add $me$number "$store" 3
      mark passed$number
      await awake$number
      add $me$number "$store" 4
      mark end$number
    fi
    facts $me$number "$store" "$work/slept"
    same "$work/four" "$work/slept"
  done
  passed "$me: a machine that sleeps, $stopped of $number stopped"

  # The first one is killed during an import; the second one goes on.
  number=0
  for delay in 0.2 0.5 0.8 1.1; do
    number=$((number + 1))
    store=$bucket/killed$number
    if [[ $me = first ]]; then
      on k$number "$store" init --share-names >/dev/null
      add k$number "$store" 1
      "$warptile" ingest --store "$store" --local-state-dir "$work/k$number" "${flags[@]}" \
        --input "$work/2.vcf" --bulk-load --subject-id 80000 --callset-id 200 >/dev/null 2>&1 &
      sleeper=$!
      sleep "$delay"
      kill -9 $sleeper 2>/dev/null || true
      wait $sleeper 2>/dev/null || true
      rm -rf "$work/k$number" # this machine is lost
      mark killed$number
    else
      await killed$number
      add k$number "$store" 3
      [[ $(visible k$number "$store" 2) = 3 ]] || add k$number "$store" 2
      add k$number "$store" 4
      facts k$number "$store" "$work/killed"
      same "$work/four" "$work/killed"
      mark survived$number
    fi
  done
  [[ $me = second ]] || await survived4
  passed "$me: a machine that is lost"
}

# Keeps a process from ending before 65 minutes are over: it only runs for $2 s, then $3 s every 20 s.
slowly() { # process seconds seconds
  sleep "$2"
  while [[ $SECONDS -lt 3900 ]]; do
    kill -STOP "$1" 2>/dev/null || fail "ended after $SECONDS s, too early for this check"
    sleep 20
    [[ $3 = 0 ]] || { kill -CONT "$1" && sleep "$3"; }
  done
  kill -CONT "$1"
}
hour() {
  local importing exporting slow_import slow_export
  python3 -I "$here/make_vcf.py" 1500 20000 >"$work/large.vcf"
  on disk "$work/large" init >/dev/null
  on disk "$work/large" ingest --input "$work/large.vcf" --bulk-load >/dev/null
  facts disk "$work/large" "$work/large.disk"
  export WARPTILE_LEASE_SECONDS=300 RAYON_NUM_THREADS=1
  on fast "$bucket/fast" init >/dev/null
  on slow "$bucket/slow" init >/dev/null
  on fast "$bucket/fast" ingest --input "$work/large.vcf" --bulk-load >/dev/null
  SECONDS=0
  "$warptile" ingest --store "$bucket/slow" --local-state-dir "$work/slow" --plaintext \
    --input "$work/large.vcf" --bulk-load >/dev/null &
  importing=$!
  "$warptile" export --store "$bucket/fast" --local-state-dir "$work/fast" --plaintext \
    --format vcf --output "$work/slow.vcf" >/dev/null &
  exporting=$!
  slowly $importing 0 0.1 &
  slow_import=$!
  slowly $exporting 1 0 &
  slow_export=$!
  wait $slow_import
  wait $slow_export
  wait $importing || fail "the long import"
  passed "an import longer than a sign-in"
  wait $exporting || fail "the long export"
  grep -v '^##' "$work/slow.vcf" | sed 's/\r$//' | cmp - "$work/large.disk.body"
  passed "an export longer than a sign-in"
  unset RAYON_NUM_THREADS
  facts slow "$bucket/slow" "$work/large.cloud"
  same "$work/large.disk" "$work/large.cloud"
  passed "the store of the long import"
}

case $part in
  alone | crashes | hour) $part ;;
  first | second) machines "$part" ;;
  *) fail "unknown part $part" ;;
esac
