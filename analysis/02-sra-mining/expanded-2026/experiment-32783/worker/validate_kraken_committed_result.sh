#!/usr/bin/env bash
set -euo pipefail

results_root=""; run=""; database_id=""; method_id=""; lock_sha=""; container_sha=""; tool_root=""
while (($#)); do
  case "$1" in
    --results-root) results_root=$2; shift 2;; --run) run=$2; shift 2;; --database-id) database_id=$2; shift 2;;
    --method-id) method_id=$2; shift 2;; --database-lock-sha256) lock_sha=$2; shift 2;; --container-sha256) container_sha=$2; shift 2;;
    --tool-root) tool_root=$2; shift 2;; *) echo "unknown argument: $1" >&2; exit 2;;
  esac
done
[[ -n $tool_root ]] || tool_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
status="$results_root/$run.$database_id.kraken.status.json"
archive=$(STATUS="$status" python -c 'import json,os,pathlib,sys; a=json.load(open(os.environ["STATUS"])).get("archive",""); sys.exit(1) if not a or pathlib.PurePath(a).name!=a else print(a)')
export PYTHONPATH="$tool_root/src${PYTHONPATH:+:$PYTHONPATH}"
python "$tool_root/scripts/validate_kraken_core_nt_archive.py" \
  --archive "$results_root/$archive" --checksum "$results_root/$archive.sha256" --status "$status" \
  --expected-method-id "$method_id" --expected-database-lock-sha256 "$lock_sha" --expected-container-sha256 "$container_sha"
