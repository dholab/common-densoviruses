#!/usr/bin/env bash
set -euo pipefail

experiment_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
worker="$experiment_dir/worker/run_esviritu_dual_screen.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fakebin="$tmp/bin"
mkdir -p "$fakebin" "$tmp/db" "$tmp/filter"
call_log="$tmp/calls.log"
export FAKE_CALL_LOG="$call_log"

printf 'database fixture\n' >"$tmp/db/virus.fna"
(cd "$tmp/db" && sha256sum virus.fna >asset.sha256)
printf '>human\nACGT\n>phix\nTGCA\n' >"$tmp/filter/filter_seqs.fna"
(cd "$tmp/filter" && sha256sum filter_seqs.fna >filter_seqs.fna.sha256)

cat >"$fakebin/prefetch" <<'EOF'
#!/usr/bin/env bash
echo "prefetch $*" >>"$FAKE_CALL_LOG"
out=""; run=""
while (($#)); do case "$1" in --output-directory) out=$2; shift 2;; --max-size) shift 2;; *) run=$1; shift;; esac; done
mkdir -p "$out/$run"; printf 'sra\n' >"$out/$run/$run.sra"
EOF

cat >"$fakebin/fasterq-dump" <<'EOF'
#!/usr/bin/env bash
echo "fasterq-dump $*" >>"$FAKE_CALL_LOG"
out=""; input=""
while (($#)); do case "$1" in -O) out=$2; shift 2;; -e) shift 2;; --split-3) shift;; *) input=$1; shift;; esac; done
run=$(basename "$input"); run=${run%.sra}
printf '@read\nACGTACGT\n+\nIIIIIIII\n' >"$out/$run.fastq"
EOF

cat >"$fakebin/EsViritu" <<'EOF'
#!/usr/bin/env bash
if [[ ${1:-} == --version ]]; then
  printf '/usr/local/lib/python3.14/site-packages/EsViritu\n1.3.4\n'
  exit 0
fi
echo "EsViritu $*" >>"$FAKE_CALL_LOG"
workdir=""; output=""; sample=""; filter=""
while (($#)); do
  case "$1" in
    -wd|--working_directory) workdir=$2; shift 2;;
    -o|--output_dir) output=$2; shift 2;;
    -s|--sample) sample=$2; shift 2;;
    -f|--filter_seqs) filter=$2; shift 2;;
    *) shift;;
  esac
done
pass=sensitivity; [[ $filter == True ]] && pass=host_filtered
if [[ ${FAKE_ESV_FAIL_PASS:-} == "$pass" ]]; then
  echo "simulated EsViritu failure" >&2
  exit 42
fi
if [[ ${FAKE_ESV_NO_HIT_PASS:-} == "$pass" ]]; then
  echo "No reads aligned after initial mapping with --min-align-length 70. Exiting..." >&2
  exit 1
fi
dest="$workdir/$output"
mkdir -p "$dest"
printf 'virus\treads\nexample-virus\t2\n' >"$dest/$sample.detected_virus.info.tsv"
printf '<html>%s</html>\n' "$sample" >"$dest/$sample.html"
printf '>candidate\nACGT\n' >"$dest/$sample.consensus.fasta"
printf 'large binary excluded\n' >"$dest/$sample.bam"
EOF

cat >"$fakebin/find" <<'EOF'
#!/usr/bin/env bash
for argument in "$@"; do
  if [[ $argument == -100M ]]; then
    echo "find: unsupported BusyBox size suffix: $argument" >&2
    exit 1
  fi
done
exec /usr/bin/find "$@"
EOF
chmod +x "$fakebin"/*

run_worker() {
  local staging=$1
  shift
  mkdir -p "$staging" "$staging/scratch"
  PATH="$fakebin:$PATH" "$worker" \
    --run ERR13760299 --layout SE --passes sensitivity,host_filtered \
    --min-align-length 70 --database-dir "$tmp/db" --filter-dir "$tmp/filter" \
    --staging-root "$staging" --scratch-root "$staging/scratch" \
    --cpus 4 --memory-mb 8192 --disk-kib 31457280 --expected-bytes 278000000 \
    "$@"
}

staging="$tmp/staging-success"
run_worker "$staging"
test "$(grep -c '^prefetch ' "$call_log")" -eq 1
test "$(grep -c '^fasterq-dump ' "$call_log")" -eq 1
test "$(grep -c '^EsViritu ' "$call_log")" -eq 2
grep -q -- '-f False.*--min-align-length 70' "$call_log"
grep -q -- '-f True.*--filter_dir .*--min-align-length 70' "$call_log"
grep -q -- '-q False' "$call_log"
grep -q -- '--dedup False' "$call_log"

archive="$staging/results/ERR13760299.esviritu-results.tar.gz"
status="$staging/results/ERR13760299.esviritu.status.json"
test -s "$archive"
test -s "$archive.sha256"
test -s "$status"
(cd "$staging/results" && sha256sum -c ERR13760299.esviritu-results.tar.gz.sha256)
tar -tzf "$archive" >"$tmp/archive-list.txt"
grep -q 'sensitivity/.*detected_virus.info.tsv' "$tmp/archive-list.txt"
grep -q 'host_filtered/.*consensus.fasta' "$tmp/archive-list.txt"
grep -q 'sensitivity/esviritu.log' "$tmp/archive-list.txt"
! grep -Eq '\.(bam|fastq|sra)$' "$tmp/archive-list.txt"
grep -q '"sensitivity": "complete"' "$status"
grep -q '"host_filtered": "complete"' "$status"
grep -q '"EsViritu": "1.3.4"' "$status"
test -z "$(find "$staging/scratch" -mindepth 1 -print -quit)"

before=$(grep -c '^prefetch ' "$call_log")
stripped="$tmp/stripped-archive"
mkdir -p "$stripped/sensitivity" "$stripped/host_filtered"
printf '{}\n' >"$stripped/manifest.json"
printf 'log only\n' >"$stripped/sensitivity/esviritu.log"
printf 'log only\n' >"$stripped/host_filtered/esviritu.log"
tar -czf "$archive" -C "$stripped" .
stripped_digest=$(sha256sum "$archive" | cut -d ' ' -f 1)
printf '%s  %s\n' "$stripped_digest" "$(basename "$archive")" >"$archive.sha256"
sed -i -E "s/(\"archive_sha256\": \")[0-9a-f]{64}/\1$stripped_digest/" "$status"
run_worker "$staging"
test "$(grep -c '^prefetch ' "$call_log")" -eq "$((before + 1))"

before=$((before + 1))
run_worker "$staging"
test "$(grep -c '^prefetch ' "$call_log")" -eq "$before"

printf 'stale checksum\n' >"$archive.sha256"
run_worker "$staging"
test "$(grep -c '^prefetch ' "$call_log")" -eq "$((before + 1))"

nohit_staging="$tmp/staging-nohit"
FAKE_ESV_NO_HIT_PASS=sensitivity run_worker "$nohit_staging"
grep -q '"sensitivity": "no_hits"' "$nohit_staging/results/ERR13760299.esviritu.status.json"
tar -tzf "$nohit_staging/results/ERR13760299.esviritu-results.tar.gz" | grep -q 'sensitivity/esviritu.log'
test -z "$(find "$nohit_staging/scratch" -mindepth 1 -print -quit)"

failed_staging="$tmp/staging-failed"
set +e
FAKE_ESV_FAIL_PASS=host_filtered run_worker "$failed_staging"
failure_rc=$?
set -e
test "$failure_rc" -eq 30
test ! -e "$failed_staging/results/ERR13760299.esviritu-results.tar.gz"
grep -q '"status": "failed"' "$failed_staging/results/ERR13760299.esviritu.status.json"
grep -q '"stage": "host_filtered"' "$failed_staging/results/ERR13760299.esviritu.status.json"
test -z "$(find "$failed_staging/scratch" -mindepth 1 -print -quit)"

echo "EsViritu worker lifecycle tests passed"
