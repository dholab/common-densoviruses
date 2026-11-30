#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
worker="$root/worker/run_kraken_core_nt_smoke.sh"
grep -q 'src/densovirus_sra/config.py' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q -- '--database-id core-nt-20251015' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q -- '--db-source /staging/groups/oconnor_group/32740/ref/k2/core-nt-20251015/index' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q -- '--db-lock provenance/core-nt-20251015-database-lock.json' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q '^request_cpus = 8$' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q '^request_memory = 491520MB$' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q '^request_disk = 524288000KB$' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q 'kraken2-2.1.5_bracken-3.1_sratoolkit-3.4.1-ca1.sif' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q -- '--container-sha256 577463de2bd1dc1567f99939ccf4687a337c05c838d37c8eec47fccf81648939' "$root/campaigns/kraken-core-nt-smoke/map.sub"
grep -q 'database-id viral-20260626' "$root/campaigns/kraken-viral-smoke/map.sub"
grep -q 'src/densovirus_sra/config.py' "$root/campaigns/kraken-viral-smoke/map.sub"
grep -q '^request_disk = 33554432KB$' "$root/campaigns/kraken-viral-smoke/map.sub"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fakebin="$tmp/bin"
db="$tmp/db-source"
staging="$tmp/staging"
mkdir -p "$fakebin" "$db" "$staging/results" "$staging/scratch"
call_log="$tmp/calls.log"
export FAKE_CALL_LOG="$call_log"

for name in hash.k2d opts.k2d taxo.k2d database75mers.kmer_distrib; do
  printf '%s fixture\n' "$name" >"$db/$name"
done
DB_PATH="$db" LOCK_PATH="$tmp/database-lock.json" python - <<'PY'
import hashlib, json, os
from pathlib import Path
root=Path(os.environ['DB_PATH'])
files={}
for path in sorted(root.iterdir()):
    files[path.name]={'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
Path(os.environ['LOCK_PATH']).write_text(json.dumps({'schema':'kraken-database-lock-v1','database':'viral-20260626','files':files},sort_keys=True)+'\n')
PY

cat >"$fakebin/prefetch" <<'EOF'
#!/usr/bin/env bash
echo "prefetch $*" >>"$FAKE_CALL_LOG"
out=""; run=""
while (($#)); do case "$1" in --output-directory) out=$2; shift 2;; --max-size) shift 2;; *) run=$1; shift;; esac; done
if [[ ${FAKE_PREFETCH_FAIL_RUN:-} == "$run" ]]; then exit 7; fi
mkdir -p "$out/$run"; printf 'sra\n' >"$out/$run/$run.sra"
EOF
cat >"$fakebin/fasterq-dump" <<'EOF'
#!/usr/bin/env bash
echo "fasterq-dump $*" >>"$FAKE_CALL_LOG"
out=""; input=""
while (($#)); do case "$1" in -O) out=$2; shift 2;; -e) shift 2;; --split-3|--size-check) [[ $1 == --size-check ]] && shift; shift;; *) input=$1; shift;; esac; done
run=$(basename "$input"); run=${run%.sra}
printf '@r1\n%s\n+\n%s\n@r2\n%s\n+\n%s\n' "$(printf 'A%.0s' {1..76})" "$(printf 'I%.0s' {1..76})" "$(printf 'C%.0s' {1..76})" "$(printf 'I%.0s' {1..76})" >"$out/$run.fastq"
EOF
cat >"$fakebin/kraken2" <<'EOF'
#!/usr/bin/env bash
if [[ ${1:-} == --version ]]; then echo 'Kraken version 2.1.5'; exit 0; fi
echo "kraken2 $*" >>"$FAKE_CALL_LOG"
report=""; output=""; db=""
while (($#)); do case "$1" in --report) report=$2; shift 2;; --output) output=$2; shift 2;; --db) db=$2; shift 2;; --threads|--confidence|--minimum-hit-groups) shift 2;; *) shift;; esac; done
test -s "$db/hash.k2d"
printf 'C\tr1\t123\t76\t123:4\nU\tr2\t0\t76\t0:0\n' >"$output"
printf '50.00\t1\t1\tU\t0\tunclassified\n50.00\t1\t0\tR\t1\troot\n' >"$report"
EOF
cat >"$fakebin/bracken" <<'EOF'
#!/usr/bin/env bash
if [[ ${1:-} == -v ]]; then echo 'Bracken v3.0.1'; exit 0; fi
echo "bracken $*" >>"$FAKE_CALL_LOG"
out=""; updated=""; db=""
while (($#)); do case "$1" in -o) out=$2; shift 2;; -w) updated=$2; shift 2;; -d) db=$2; shift 2;; -i|-r|-l|-t) shift 2;; *) shift;; esac; done
test -s "$db/database75mers.kmer_distrib"
printf 'name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\nvirus\t123\tS\t1\t0\t1\t1.0\n' >"$out"
printf '50.00\t1\t1\tS\t123\tvirus\n' >"$updated"
EOF
cat >"$fakebin/find" <<'EOF'
#!/usr/bin/env bash
for arg in "$@"; do
  if [[ $arg == -printf ]]; then
    echo 'find: unrecognized: -printf' >&2
    exit 1
  fi
done
exec /usr/bin/find "$@"
EOF
chmod +x "$fakebin"/*

PATH="$fakebin:$PATH" "$worker" \
  --run ERR13760299 --database-id viral-20260626 --original-reads 2 --base-count 152 \
  --db-source "$db" --db-lock "$tmp/database-lock.json" \
  --results-root "$staging/results" --scratch-root "$staging/scratch" \
  --container-sha256 "$(printf 'c%.0s' {1..64})" --cpus 8 --scratch-margin-bytes 0 --tool-root "$root"

status="$staging/results/ERR13760299.viral-20260626.kraken.status.json"
test -s "$status"
archive=$(STATUS="$status" python -c 'import json,os; print(json.load(open(os.environ["STATUS"]))["archive"])')
test -s "$staging/results/$archive"
PYTHONPATH="$root/src" python "$root/scripts/validate_kraken_core_nt_archive.py" \
  --archive "$staging/results/$archive" --checksum "$staging/results/$archive.sha256" --status "$status" >/dev/null
grep -q -- '--confidence 0.2' "$call_log"
grep -q -- '--minimum-hit-groups 2' "$call_log"
grep -q -- '-r 75' "$call_log"
grep -q -- '-l S' "$call_log"
grep -q -- '-t 1' "$call_log"
test -z "$(find "$staging/scratch" -mindepth 1 -print -quit)"

before=$(wc -l <"$call_log")
PATH="$fakebin:$PATH" "$worker" \
  --run ERR13760299 --database-id viral-20260626 --original-reads 2 --base-count 152 \
  --db-source "$db" --db-lock "$tmp/database-lock.json" \
  --results-root "$staging/results" --scratch-root "$staging/scratch" \
  --container-sha256 "$(printf 'c%.0s' {1..64})" --cpus 8 --scratch-margin-bytes 0 --tool-root "$root"
test "$(wc -l <"$call_log")" -eq "$before"

DB_PATH="$db" LOCK_PATH="$tmp/core-database-lock.json" python - <<'PY'
import hashlib, json, os
from pathlib import Path
root=Path(os.environ['DB_PATH'])
files={path.name:{'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()} for path in sorted(root.iterdir())}
Path(os.environ['LOCK_PATH']).write_text(json.dumps({'schema':'kraken-core-nt-database-lock-v1','database':'core-nt-20251015','files':files},sort_keys=True)+'\n')
PY
PATH="$fakebin:$PATH" "$worker" \
  --run ERR13760299 --database-id core-nt-20251015 --original-reads 2 --base-count 152 \
  --db-source "$db" --db-lock "$tmp/core-database-lock.json" \
  --results-root "$staging/results" --scratch-root "$staging/scratch" \
  --container-sha256 "$(printf 'c%.0s' {1..64})" --cpus 8 --scratch-margin-bytes 0 --tool-root "$root"
core_status="$staging/results/ERR13760299.core-nt-20251015.kraken.status.json"
test -s "$core_status"
core_archive=$(STATUS="$core_status" python -c 'import json,os; print(json.load(open(os.environ["STATUS"]))["archive"])')
test "$archive" != "$core_archive"
PYTHONPATH="$root/src" python "$root/scripts/validate_kraken_core_nt_archive.py" \
  --archive "$staging/results/$core_archive" --checksum "$staging/results/$core_archive.sha256" --status "$core_status" >/dev/null

local_stage="$tmp/local-stage"
mkdir -p "$local_stage/results" "$local_stage/scratch" "$local_stage/partials"
METHOD_FILE="$tmp/method.json" LOCK_FILE="$tmp/core-database-lock.json" python - <<'PY'
import hashlib,json,os,pathlib
p={"schema":"kraken-method-v1","database_id":"core-nt-20251015","container_sha256":"c"*64,"database_lock_sha256":hashlib.sha256(pathlib.Path(os.environ["LOCK_FILE"]).read_bytes()).hexdigest(),"kraken_version":"Kraken version 2.1.5","bracken_package":"3.1--h9948957_0","bracken_version":"Bracken v3.0.1","kraken":{"confidence":0.2,"minimum_hit_groups":2},"bracken":{"read_length":75,"rank":"S","threshold":1}}
p["method_id"]=hashlib.sha256(json.dumps({k:v for k,v in p.items() if k!="method_id"},sort_keys=True,separators=(",",":")).encode()).hexdigest()
pathlib.Path(os.environ["METHOD_FILE"]).write_text(json.dumps(p,sort_keys=True)+"\n")
PY
PATH="$fakebin:$PATH" "$root/worker/run_kraken_core_nt_run.sh" \
  --run ERR13760302 --database-id core-nt-20251015 --original-reads 2 --base-count 152 \
  --local-db "$db" --method-file "$tmp/method.json" --database-lock-manifest "$tmp/core-database-lock.json" \
  --results-root "$local_stage/results" --run-scratch-root "$local_stage/scratch" --partial-root "$local_stage/partials" \
  --attempt-result "$local_stage/partials/ERR13760302.attempt.json" --shard-id core-nt-001 \
  --database-copy-timing /dev/null --cpus 3 --scratch-margin-bytes 0 --tool-root "$root"
test -s "$local_stage/partials/ERR13760302.attempt.json"
test -z "$(find "$local_stage/scratch" -mindepth 1 -print -quit)"
local_status="$local_stage/results/ERR13760302.core-nt-20251015.kraken.status.json"
local_archive=$(STATUS="$local_status" python -c 'import json,os; print(json.load(open(os.environ["STATUS"]))["archive"])')
method_id=$(METHOD_FILE="$tmp/method.json" python -c 'import json,os; print(json.load(open(os.environ["METHOD_FILE"]))["method_id"])')
lock_sha=$(sha256sum "$tmp/core-database-lock.json" | cut -d ' ' -f 1)
PYTHONPATH="$root/src" python "$root/scripts/validate_kraken_core_nt_archive.py" \
  --archive "$local_stage/results/$local_archive" --checksum "$local_stage/results/$local_archive.sha256" --status "$local_status" \
  --expected-method-id "$method_id" --expected-database-lock-sha256 "$lock_sha" --expected-container-sha256 "$(printf 'c%.0s' {1..64})" >/dev/null
tar -xOf "$local_stage/results/$local_archive" ERR13760302_core_nt_20251015_kraken/provenance.json | python -c 'import json,sys; assert json.load(sys.stdin)["commands"]["kraken2"][1] == 3'

STATUS="$local_status" python - <<'PY'
import json,os,pathlib
p=pathlib.Path(os.environ['STATUS']); value=json.loads(p.read_text()); value['method_id']='d'*64; p.write_text(json.dumps(value)+'\n')
PY
before_obsolete=$(wc -l <"$call_log")
PATH="$fakebin:$PATH" "$root/worker/run_kraken_core_nt_run.sh" \
  --run ERR13760302 --database-id core-nt-20251015 --original-reads 2 --base-count 152 \
  --local-db "$db" --method-file "$tmp/method.json" --database-lock-manifest "$tmp/core-database-lock.json" \
  --results-root "$local_stage/results" --run-scratch-root "$local_stage/scratch" --partial-root "$local_stage/partials" \
  --attempt-result "$local_stage/partials/ERR13760302-rerun.attempt.json" --shard-id core-nt-001 \
  --database-copy-timing /dev/null --cpus 3 --scratch-margin-bytes 0 --tool-root "$root"
test "$(wc -l <"$call_log")" -gt "$before_obsolete"
PYTHONPATH="$root/src" python "$root/scripts/validate_kraken_core_nt_archive.py" \
  --archive "$local_stage/results/$local_archive" --checksum "$local_stage/results/$local_archive.sha256" --status "$local_status" \
  --expected-method-id "$method_id" --expected-database-lock-sha256 "$lock_sha" --expected-container-sha256 "$(printf 'c%.0s' {1..64})" >/dev/null
test -n "$(find "$local_stage/partials" -name 'ERR13760302.core-nt-20251015.kraken.status.json.invalid.*' -print -quit)"

set +e
FAKE_PREFETCH_FAIL_RUN=ERR13760303 PATH="$fakebin:$PATH" "$root/worker/run_kraken_core_nt_run.sh" \
  --run ERR13760303 --database-id core-nt-20251015 --original-reads 2 --base-count 152 \
  --local-db "$db" --method-file "$tmp/method.json" --database-lock-manifest "$tmp/core-database-lock.json" \
  --results-root "$local_stage/results" --run-scratch-root "$local_stage/scratch" --partial-root "$local_stage/partials" \
  --attempt-result "$local_stage/partials/ERR13760303.attempt.json" --shard-id core-nt-001 \
  --database-copy-timing /dev/null --cpus 3 --scratch-margin-bytes 0 --tool-root "$root"
prefetch_rc=$?
set -e
test "$prefetch_rc" -eq 10
python -c 'import json,sys; p=json.load(open(sys.argv[1])); assert p["exit_code"]==10 and p["last_stage"]=="prefetch"' "$local_stage/partials/ERR13760303.attempt.json"

isolated="$tmp/isolated"
mkdir -p "$isolated/scripts" "$isolated/src/densovirus_sra"
cp "$root/scripts/validate_kraken_core_nt_archive.py" "$isolated/scripts/"
cp "$root/src/densovirus_sra/"{__init__.py,config.py,kraken_core_nt_archive.py} "$isolated/src/densovirus_sra/"
PYTHONPATH="$isolated/src" python "$isolated/scripts/validate_kraken_core_nt_archive.py" --help >/dev/null

echo 'Database-parameterized Kraken worker lifecycle test passed'
