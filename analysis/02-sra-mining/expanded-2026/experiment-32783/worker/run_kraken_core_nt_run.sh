#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
run=""; original_reads=""; base_count=""; database_id=""; local_db=""; method_file=""
results_root=""; run_scratch_root=""; partial_root=""; attempt_result=""; shard_id=""; database_copy_timing=""; cpus="8"; tool_root=""
database_lock_manifest=""
scratch_margin_bytes=$((20 * 1024 * 1024 * 1024))
while (($#)); do
  case "$1" in
    --run) run=$2; shift 2;; --original-reads) original_reads=$2; shift 2;; --base-count) base_count=$2; shift 2;;
    --database-id) database_id=$2; shift 2;; --local-db) local_db=$2; shift 2;; --method-file) method_file=$2; shift 2;;
    --results-root) results_root=$2; shift 2;; --run-scratch-root) run_scratch_root=$2; shift 2;; --partial-root) partial_root=$2; shift 2;;
    --attempt-result) attempt_result=$2; shift 2;; --shard-id) shard_id=$2; shift 2;; --database-copy-timing) database_copy_timing=$2; shift 2;;
    --database-lock-manifest) database_lock_manifest=$2; shift 2;;
    --scratch-margin-bytes) scratch_margin_bytes=$2; shift 2;;
    --cpus) cpus=$2; shift 2;; --tool-root) tool_root=$2; shift 2;; *) echo "unknown argument: $1" >&2; exit 2;;
  esac
done
[[ -n $tool_root ]] || tool_root=$(cd "$script_dir/.." && pwd)
[[ -n $database_lock_manifest ]] || database_lock_manifest="$tool_root/provenance/core-nt-20251015-database-lock.json"
container_sha=$(METHOD_FILE="$method_file" python -c 'import json,os; print(json.load(open(os.environ["METHOD_FILE"]))["container_sha256"])')
exec "$script_dir/run_kraken_core_nt_smoke.sh" \
  --run "$run" --database-id "$database_id" --original-reads "$original_reads" --base-count "$base_count" \
  --db-source "$local_db" --db-lock "$database_lock_manifest" \
  --results-root "$results_root" --scratch-root "$run_scratch_root" --container-sha256 "$container_sha" \
  --cpus "$cpus" --tool-root "$tool_root" --preverified-db "$local_db" --method-file "$method_file" \
  --attempt-result "$attempt_result" --shard-id "$shard_id" --database-copy-timing "$database_copy_timing" --partial-root "$partial_root" \
  --scratch-margin-bytes "$scratch_margin_bytes"
