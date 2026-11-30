#!/usr/bin/env bash
set -euo pipefail

run=""
layout=""
passes=""
min_align_length=0
database_dir=""
filter_dir=""
staging_root=""
scratch_root="${_CONDOR_SCRATCH_DIR:-${TMPDIR:-/tmp}}"
cpus="${REQUEST_CPUS:-2}"
memory_mb=0
disk_kib=0
expected_bytes=0

while (($#)); do
  case "$1" in
    --run) run=$2; shift 2 ;;
    --layout) layout=$2; shift 2 ;;
    --passes) passes=$2; shift 2 ;;
    --min-align-length) min_align_length=$2; shift 2 ;;
    --database-dir) database_dir=$2; shift 2 ;;
    --filter-dir) filter_dir=$2; shift 2 ;;
    --staging-root) staging_root=$2; shift 2 ;;
    --scratch-root) scratch_root=$2; shift 2 ;;
    --cpus) cpus=$2; shift 2 ;;
    --memory-mb) memory_mb=$2; shift 2 ;;
    --disk-kib) disk_kib=$2; shift 2 ;;
    --expected-bytes) expected_bytes=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

if [[ -z $run || -z $layout || -z $passes || -z $database_dir || -z $filter_dir || -z $staging_root ]]; then
  echo "missing required EsViritu worker argument" >&2
  exit 2
fi
if [[ ! $run =~ ^[DES]RR[0-9]+$ ]]; then
  echo "invalid run accession: $run" >&2
  exit 2
fi
if [[ $layout != SE ]]; then
  echo "EsViritu priority worker requires single-end input" >&2
  exit 2
fi
if [[ $passes != sensitivity,host_filtered ]]; then
  echo "passes must be sensitivity,host_filtered" >&2
  exit 2
fi
for value in "$min_align_length" "$cpus" "$memory_mb" "$disk_kib" "$expected_bytes"; do
  if [[ ! $value =~ ^[0-9]+$ ]]; then
    echo "numeric resource arguments must be nonnegative integers" >&2
    exit 2
  fi
done
if ((min_align_length < 1 || min_align_length > 76 || cpus < 1)); then
  echo "invalid minimum alignment length or CPU count" >&2
  exit 2
fi

mkdir -p "$staging_root/results" "$scratch_root"
results_dir="$staging_root/results"
final_archive="$results_dir/$run.esviritu-results.tar.gz"
final_sha="$final_archive.sha256"
final_status="$results_dir/$run.esviritu.status.json"
token="tmp.$$"
temp_archive="$results_dir/$run.esviritu-results.tar.gz.$token"
temp_sha="$results_dir/$run.esviritu-results.tar.gz.sha256.$token"
temp_status="$results_dir/$run.esviritu.status.json.$token"

started_at=$(date -u +%Y-%m-%dT%H:%M:%SZ)
current_stage="validation"
error_category="input_validation_failure"
retryable=false
failure_exit=20
raw_exit_code=0
archive_digest=""
database_digest=""
filter_digest=""
sensitivity_state="not_started"
host_filtered_state="not_started"
work_dir=""

write_status() {
  local status_value=$1
  local exit_value=$2
  STATUS_VALUE=$status_value EXIT_VALUE=$exit_value RAW_EXIT_VALUE=$raw_exit_code \
    RUN_VALUE=$run STAGE_VALUE=$current_stage ERROR_VALUE=$error_category RETRY_VALUE=$retryable \
    STARTED_VALUE=$started_at FINISHED_VALUE="$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    ARCHIVE_VALUE=$archive_digest DB_VALUE=$database_digest FILTER_VALUE=$filter_digest \
    SENSITIVITY_VALUE=$sensitivity_state HOST_VALUE=$host_filtered_state \
    MIN_ALIGN_VALUE=$min_align_length CPUS_VALUE=$cpus MEMORY_VALUE=$memory_mb \
    DISK_VALUE=$disk_kib EXPECTED_VALUE=$expected_bytes \
    ESV_VERSION="$(EsViritu --version 2>/dev/null | grep -E '^[0-9]+\.[0-9]+\.[0-9]+$' | tail -n 1 || true)" \
    python -c 'import json, os, sys; json.dump({"run_accession": os.environ["RUN_VALUE"], "status": os.environ["STATUS_VALUE"], "exit_code": int(os.environ["EXIT_VALUE"]), "raw_exit_code": int(os.environ["RAW_EXIT_VALUE"]), "stage": os.environ["STAGE_VALUE"], "error_category": os.environ["ERROR_VALUE"], "retryable": os.environ["RETRY_VALUE"] == "true", "started_at": os.environ["STARTED_VALUE"], "finished_at": os.environ["FINISHED_VALUE"], "archive_sha256": os.environ["ARCHIVE_VALUE"], "database_digest": os.environ["DB_VALUE"], "filter_sha256": os.environ["FILTER_VALUE"], "min_align_length": int(os.environ["MIN_ALIGN_VALUE"]), "passes": {"sensitivity": os.environ["SENSITIVITY_VALUE"], "host_filtered": os.environ["HOST_VALUE"]}, "resources": {"cpus": int(os.environ["CPUS_VALUE"]), "memory_mb": int(os.environ["MEMORY_VALUE"]), "disk_kib": int(os.environ["DISK_VALUE"]), "expected_bytes": int(os.environ["EXPECTED_VALUE"])}, "tools": {"EsViritu": os.environ["ESV_VERSION"]}}, sys.stdout, indent=2, sort_keys=True); print()' >"$temp_status"
}

artifacts_valid() {
  [[ -s $final_archive && -s $final_sha && -s $final_status ]] || return 1
  STATUS_PATH=$final_status SHA_PATH=$final_sha ARCHIVE_PATH=$final_archive \
    RUN_VALUE=$run DB_VALUE=$database_digest FILTER_VALUE=$filter_digest \
    MIN_ALIGN_VALUE=$min_align_length \
    python -c 'import json, os, pathlib, re, sys, tarfile; status=json.loads(pathlib.Path(os.environ["STATUS_PATH"]).read_text()); fields=pathlib.Path(os.environ["SHA_PATH"]).read_text().split(); passes=status.get("passes", {}); valid_states={"complete", "no_hits"}; names={name.removeprefix("./") for name in tarfile.open(os.environ["ARCHIVE_PATH"], "r:gz").getnames()}; required={"manifest.json", "sensitivity/esviritu.log", "host_filtered/esviritu.log"}; scientific_suffixes=(".tsv", ".csv", ".json", ".yaml", ".yml", ".fasta", ".fa", ".fna", ".html", ".txt", ".md"); payload_ok=required <= names and all(passes.get(pass_name)=="no_hits" or any(name.startswith(pass_name+"/") and name.endswith(scientific_suffixes) for name in names) for pass_name in ("sensitivity", "host_filtered")); ok=len(fields)==2 and re.fullmatch(r"[0-9a-f]{64}",fields[0]) and fields[1].lstrip("*")==os.environ["RUN_VALUE"]+".esviritu-results.tar.gz" and status.get("run_accession")==os.environ["RUN_VALUE"] and status.get("status")=="success" and status.get("archive_sha256")==fields[0] and status.get("database_digest")==os.environ["DB_VALUE"] and status.get("filter_sha256")==os.environ["FILTER_VALUE"] and status.get("min_align_length")==int(os.environ["MIN_ALIGN_VALUE"]) and passes.get("sensitivity") in valid_states and passes.get("host_filtered") in valid_states and payload_ok; sys.exit(0 if ok else 1)' >/dev/null 2>&1 || return 1
  (cd "$results_dir" && sha256sum -c "$(basename "$final_sha")" >/dev/null 2>&1) || return 1
  tar -tzf "$final_archive" >/dev/null 2>&1
}

cleanup() {
  local exit_code=$?
  set +e
  if ((exit_code != 0)); then
    raw_exit_code=$exit_code
    write_status failed "$failure_exit"
    mv -f "$temp_status" "$final_status"
  fi
  if [[ -n $work_dir && -d $work_dir ]]; then
    rm -rf "$work_dir"
  fi
  rm -f "$temp_archive" "$temp_sha" "$temp_status"
  trap - EXIT
  if ((exit_code != 0)); then
    exit "$failure_exit"
  fi
  exit 0
}
trap cleanup EXIT

if [[ ! -d $database_dir || ! -s $database_dir/asset.sha256 ]]; then
  echo "EsViritu database or checksum manifest is missing" >&2
  exit 20
fi
if ! (cd "$database_dir" && sha256sum -c asset.sha256 >/dev/null 2>&1); then
  echo "EsViritu database checksum validation failed" >&2
  exit 20
fi
database_digest=$(cut -d ' ' -f 1 "$database_dir/asset.sha256" | head -n 1)
if [[ ! -s $filter_dir/filter_seqs.fna || ! -s $filter_dir/filter_seqs.fna.sha256 ]]; then
  echo "host/PhiX filter or checksum is missing" >&2
  exit 20
fi
if ! (cd "$filter_dir" && sha256sum -c filter_seqs.fna.sha256 >/dev/null 2>&1); then
  echo "host/PhiX filter checksum validation failed" >&2
  exit 20
fi
filter_digest=$(cut -d ' ' -f 1 "$filter_dir/filter_seqs.fna.sha256" | head -n 1)

if artifacts_valid; then
  trap - EXIT
  exit 0
fi

work_dir=$(mktemp -d "$scratch_root/$run.esviritu.XXXXXXXX")
mkdir -p "$work_dir/sra" "$work_dir/fastq" "$work_dir/passes" "$work_dir/package"

current_stage="download"
error_category="download_failure"
retryable=true
failure_exit=10
prefetch --max-size u --output-directory "$work_dir/sra" "$run"
sra_path="$work_dir/sra/$run/$run.sra"
[[ -f $sra_path ]] || sra_path="$work_dir/sra/$run"

current_stage="fastq"
error_category="input_materialization_failure"
fasterq-dump --split-3 -e "$cpus" -O "$work_dir/fastq" "$sra_path"
fastq="$work_dir/fastq/$run.fastq"
if [[ ! -s $fastq || -e $work_dir/fastq/${run}_1.fastq || -e $work_dir/fastq/${run}_2.fastq ]]; then
  current_stage="layout_validation"
  error_category="layout_mismatch"
  retryable=false
  failure_exit=20
  echo "single-end run did not produce exactly one FASTQ" >&2
  exit 20
fi

copy_compact_outputs() {
  local pass=$1
  local pass_work=$2
  local package_pass="$work_dir/package/$pass"
  mkdir -p "$package_pass"
  cp "$pass_work/esviritu.log" "$package_pass/esviritu.log"
  local output_root="$pass_work/results"
  [[ -d $output_root ]] || return 0
  while IFS= read -r -d '' source; do
    local relative=${source#"$output_root/"}
    mkdir -p "$package_pass/$(dirname "$relative")"
    cp "$source" "$package_pass/$relative"
  done < <(find "$output_root" -type f -size -104857600c \( \
    -name '*.tsv' -o -name '*.csv' -o -name '*.json' -o -name '*.yaml' -o \
    -name '*.yml' -o -name '*.fasta' -o -name '*.fa' -o -name '*.fna' -o \
    -name '*.html' -o -name '*.log' -o -name '*.txt' -o -name '*.md' \
    \) -print0)
}

run_pass() {
  local pass=$1
  local filter_value=False
  [[ $pass == host_filtered ]] && filter_value=True
  local pass_work="$work_dir/passes/$pass"
  mkdir -p "$pass_work"
  current_stage=$pass
  error_category="esviritu_${pass}_failure"
  retryable=false
  failure_exit=30
  local command=(
    EsViritu -r "$fastq" -s "${run}_${pass}" -o results -p unpaired -t "$cpus"
    -q False -f "$filter_value"
  )
  if [[ $filter_value == True ]]; then
    command+=(--filter_dir "$filter_dir")
  fi
  command+=(
    --db "$database_dir" -wd "$pass_work" --temp "$work_dir/temp/$pass"
    --keep False --dedup False --min-align-length "$min_align_length"
  )
  set +e
  "${command[@]}" >"$pass_work/esviritu.log" 2>&1
  local pass_rc=$?
  set -e
  local state=complete
  if ((pass_rc != 0)); then
    if ((pass_rc == 1)) && grep -q 'No reads aligned after' "$pass_work/esviritu.log"; then
      state=no_hits
    else
      cat "$pass_work/esviritu.log" >&2
      return "$pass_rc"
    fi
  fi
  copy_compact_outputs "$pass" "$pass_work"
  if [[ $pass == sensitivity ]]; then
    sensitivity_state=$state
  else
    host_filtered_state=$state
  fi
}

run_pass sensitivity
run_pass host_filtered

current_stage="package"
error_category="output_packaging_failure"
failure_exit=30
PACKAGE_PATH="$work_dir/package/manifest.json" RUN_VALUE=$run DB_VALUE=$database_digest \
  FILTER_VALUE=$filter_digest SENSITIVITY_VALUE=$sensitivity_state HOST_VALUE=$host_filtered_state \
  MIN_ALIGN_VALUE=$min_align_length \
  python -c 'import json, os, pathlib; pathlib.Path(os.environ["PACKAGE_PATH"]).write_text(json.dumps({"run_accession": os.environ["RUN_VALUE"], "database_digest": os.environ["DB_VALUE"], "filter_sha256": os.environ["FILTER_VALUE"], "min_align_length": int(os.environ["MIN_ALIGN_VALUE"]), "passes": {"sensitivity": os.environ["SENSITIVITY_VALUE"], "host_filtered": os.environ["HOST_VALUE"]}}, indent=2, sort_keys=True)+"\n")'
tar -czf "$temp_archive" -C "$work_dir/package" .
archive_digest=$(sha256sum "$temp_archive" | cut -d ' ' -f 1)
printf '%s  %s\n' "$archive_digest" "$(basename "$final_archive")" >"$temp_sha"

current_stage="complete"
error_category="none"
retryable=false
raw_exit_code=0
write_status success 0

current_stage="publish"
mv -f "$temp_archive" "$final_archive"
mv -f "$temp_sha" "$final_sha"
mv -f "$temp_status" "$final_status"
