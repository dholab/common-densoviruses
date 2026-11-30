#!/usr/bin/env bash
set -euo pipefail

shard_id=""; run_manifest=""; run_manifest_sha256=""; method_file=""; db_source=""; database_lock_manifest=""
results_root=""; ledger_root=""; partial_root=""; scratch_root="${_CONDOR_SCRATCH_DIR:-${TMPDIR:-/tmp}}"
cpus=8; stop_starting_after_seconds=79200; scratch_margin_bytes=$((20 * 1024 * 1024 * 1024)); tool_root=""
while (($#)); do
  case "$1" in
    --shard-id) shard_id=$2; shift 2;; --run-manifest) run_manifest=$2; shift 2;; --run-manifest-sha256) run_manifest_sha256=$2; shift 2;;
    --method-file) method_file=$2; shift 2;; --db-source) db_source=$2; shift 2;; --database-lock-manifest) database_lock_manifest=$2; shift 2;;
    --results-root) results_root=$2; shift 2;; --ledger-root) ledger_root=$2; shift 2;; --partial-root) partial_root=$2; shift 2;;
    --scratch-root) scratch_root=$2; shift 2;; --cpus) cpus=$2; shift 2;; --stop-starting-after-seconds) stop_starting_after_seconds=$2; shift 2;;
    --scratch-margin-bytes) scratch_margin_bytes=$2; shift 2;; --tool-root) tool_root=$2; shift 2;; *) echo "unknown argument: $1" >&2; exit 2;;
  esac
done
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[[ -n $tool_root ]] || tool_root=$(cd "$script_dir/.." && pwd)
export PYTHONPATH="$tool_root/src${PYTHONPATH:+:$PYTHONPATH}"
validator="$tool_root/scripts/validate_kraken_core_nt_archive.py"
ledger_cli="$tool_root/scripts/update_kraken_core_nt_ledger.py"
run_worker="$tool_root/worker/run_kraken_core_nt_run.sh"
[[ $shard_id =~ ^core-nt-[0-9]{3}$ ]] || exit 2
for number in "$cpus" "$stop_starting_after_seconds" "$scratch_margin_bytes"; do [[ $number =~ ^[0-9]+$ ]] || exit 2; done
((cpus > 0 && stop_starting_after_seconds > 0)) || exit 2
[[ -s $run_manifest && -s $method_file && -d $db_source && -s $database_lock_manifest && -d $results_root && -d $ledger_root && -d $partial_root && -d $scratch_root ]] || exit 50
[[ -f $validator && -f $ledger_cli && -x $run_worker ]] || exit 50
[[ $(sha256sum "$run_manifest" | cut -d ' ' -f 1) == "$run_manifest_sha256" ]] || exit 50

mapfile -t method_values < <(METHOD_FILE="$method_file" python -c '
import hashlib,json,os
p=json.load(open(os.environ["METHOD_FILE"])); claimed=p.pop("method_id"); observed=hashlib.sha256(json.dumps(p,sort_keys=True,separators=(",",":")).encode()).hexdigest()
if claimed!=observed: raise SystemExit("method digest mismatch")
print(claimed); print(p["database_id"]); print(p["database_lock_sha256"]); print(p["container_sha256"])')
method_id=${method_values[0]}; database_id=${method_values[1]}; expected_lock_sha=${method_values[2]}; container_sha=${method_values[3]}
[[ $database_id == core-nt-20251015 && $(sha256sum "$database_lock_manifest" | cut -d ' ' -f 1) == "$expected_lock_sha" ]] || exit 50

lock_path="$partial_root/.$shard_id.lock"
exec {shard_lock_fd}>"$lock_path"
flock -n "$shard_lock_fd" || exit 75
ledger="$ledger_root/$shard_id.json"
python "$ledger_cli" init --path "$ledger" --shard-id "$shard_id" --manifest "$run_manifest" --manifest-sha256 "$run_manifest_sha256" --method-file "$method_file"

validate_run() {
  local run=$1 status="$results_root/$1.$database_id.kraken.status.json" archive
  [[ -s $status ]] || return 1
  archive=$(STATUS="$status" python -c 'import json,os,pathlib,sys; a=json.load(open(os.environ["STATUS"])).get("archive",""); p=pathlib.PurePath(a); sys.exit(1) if not a or p.name!=a else print(a)' 2>/dev/null) || return 1
  python "$validator" --archive "$results_root/$archive" --checksum "$results_root/$archive.sha256" --status "$status" \
    --expected-method-id "$method_id" --expected-database-lock-sha256 "$expected_lock_sha" --expected-container-sha256 "$container_sha" >/dev/null 2>&1
}

pending=0; max_bases=0
while IFS=$'\t' read -r ordinal run original_reads base_count reported_fastq_bytes; do
  [[ $ordinal == ordinal ]] && continue
  if validate_run "$run"; then
    archive=$(STATUS="$results_root/$run.$database_id.kraken.status.json" python -c 'import json,os; print(json.load(open(os.environ["STATUS"]))["archive"])')
    python "$ledger_cli" set --path "$ledger" --run "$run" --state skipped_previously_validated --archive "$archive"
  else
    pending=$((pending + 1)); ((base_count > max_bases)) && max_bases=$base_count
  fi
done <"$run_manifest"
((pending > 0)) || exit 0

shard_work=$(mktemp -d "$scratch_root/$shard_id.XXXXXXXX")
cleanup() { rc=$?; set +e; [[ ! -d $shard_work ]] || rm -rf "$shard_work"; trap - EXIT INT TERM; exit "$rc"; }
trap cleanup EXIT INT TERM
mkdir "$shard_work/db.partial" "$shard_work/runs"
required_db=(hash.k2d opts.k2d taxo.k2d database75mers.kmer_distrib)
db_bytes=0; sources=()
for name in "${required_db[@]}"; do [[ -s $db_source/$name ]] || exit 50; sources+=("$db_source/$name"); size=$(stat -c %s "$db_source/$name"); db_bytes=$((db_bytes + size)); done
available_kib=$(df -Pk "$shard_work" | awk 'NR==2 {print $4}')
required_kib=$(((db_bytes + 4 * max_bases + scratch_margin_bytes + 1023) / 1024))
((available_kib >= required_kib)) || exit 40
if [[ -x /usr/bin/time ]]; then /usr/bin/time -v -o "$shard_work/database-copy.time.txt" cp "${sources[@]}" "$shard_work/db.partial/"; else cp "${sources[@]}" "$shard_work/db.partial/"; fi
DB_DIR="$shard_work/db.partial" LOCK_PATH="$database_lock_manifest" DATABASE_ID="$database_id" python - <<'PY'
import hashlib,json,os,pathlib,sys
root=pathlib.Path(os.environ['DB_DIR']); lock=json.load(open(os.environ['LOCK_PATH']))
if lock.get('database') != os.environ['DATABASE_ID']: sys.exit(1)
for name in ('hash.k2d','opts.k2d','taxo.k2d','database75mers.kmer_distrib'):
    path=root/name; spec=lock.get('files',{}).get(name,{})
    if not path.is_file() or path.stat().st_size != spec.get('bytes'): sys.exit(1)
    digest=hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8*1024*1024), b''): digest.update(chunk)
    if digest.hexdigest() != spec.get('sha256'): sys.exit(1)
PY
mv "$shard_work/db.partial" "$shard_work/db"
local_db="$shard_work/db"; consecutive_infra=0; started=$SECONDS

while IFS=$'\t' read -r ordinal run original_reads base_count reported_fastq_bytes; do
  [[ $ordinal == ordinal ]] && continue
  validate_run "$run" && continue
  if ((SECONDS - started >= stop_starting_after_seconds)); then
    python "$ledger_cli" set --path "$ledger" --run "$run" --state deferred --failed-stage time_gate --exit-code 75
    continue
  fi
  attempt="$partial_root/$run.$shard_id.attempt.json"
  set +e
  "$run_worker" --run "$run" --original-reads "$original_reads" --base-count "$base_count" --database-id "$database_id" \
    --local-db "$local_db" --method-file "$method_file" --database-lock-manifest "$database_lock_manifest" \
    --results-root "$results_root" --run-scratch-root "$shard_work/runs" --partial-root "$partial_root" \
    --attempt-result "$attempt" --shard-id "$shard_id" --database-copy-timing "$shard_work/database-copy.time.txt" \
    --cpus "$cpus" --tool-root "$tool_root"
  rc=$?
  set -e
  if ((rc == 0)) && validate_run "$run"; then
    archive=$(STATUS="$results_root/$run.$database_id.kraken.status.json" python -c 'import json,os; print(json.load(open(os.environ["STATUS"]))["archive"])')
    python "$ledger_cli" set --path "$ledger" --run "$run" --state published --archive "$archive"
    consecutive_infra=0
  else
    stage=$(ATTEMPT="$attempt" python -c 'import json,os; p=json.load(open(os.environ["ATTEMPT"])); print(p.get("last_stage","unknown"))' 2>/dev/null || printf unknown)
    state=failed_terminal; [[ $rc == 10 || $rc == 40 || $rc == 75 ]] && state=failed_retryable
    python "$ledger_cli" set --path "$ledger" --run "$run" --state "$state" --exit-code "$rc" --failed-stage "$stage"
    if ((rc == 50)); then exit 50; fi
    if ((rc == 40)); then consecutive_infra=$((consecutive_infra + 1)); else consecutive_infra=0; fi
    ((consecutive_infra < 3)) || exit 40
  fi
done <"$run_manifest"
exit 0
