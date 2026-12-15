#!/usr/bin/env bash
set -euo pipefail

run=""
layout=""
preset=""
reference=""
staging_root=""
scratch_root="${_CONDOR_SCRATCH_DIR:-${TMPDIR:-/tmp}}"
cpus="${REQUEST_CPUS:-2}"
metrics_script=""
expected_bytes=0
memory_mb=0
disk_kib=0

while (($#)); do
  case "$1" in
    --run) run=$2; shift 2 ;;
    --layout) layout=$2; shift 2 ;;
    --preset) preset=$2; shift 2 ;;
    --reference) reference=$2; shift 2 ;;
    --staging-root) staging_root=$2; shift 2 ;;
    --scratch-root) scratch_root=$2; shift 2 ;;
    --cpus) cpus=$2; shift 2 ;;
    --expected-bytes) expected_bytes=$2; shift 2 ;;
    --memory-mb) memory_mb=$2; shift 2 ;;
    --disk-kib) disk_kib=$2; shift 2 ;;
    --metrics-script) metrics_script=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

if [[ -z $run || -z $layout || -z $preset || -z $reference || -z $staging_root ]]; then
  echo "required: --run --layout --preset --reference --staging-root" >&2
  exit 2
fi
if [[ ! $run =~ ^[DES]RR[0-9]+$ ]]; then
  echo "invalid run accession: $run" >&2
  exit 2
fi
if [[ ! $layout =~ ^(PE|SE)$ ]]; then
  echo "invalid layout: $layout" >&2
  exit 2
fi
if [[ ! $preset =~ ^(sr|map-ont|map-pb|map-hifi)$ ]]; then
  echo "invalid minimap2 preset: $preset" >&2
  exit 2
fi
if [[ ! $expected_bytes =~ ^[0-9]+$ || ! $memory_mb =~ ^[0-9]+$ || ! $disk_kib =~ ^[0-9]+$ ]]; then
  echo "expected bytes, memory MB, and disk KiB must be nonnegative integers" >&2
  exit 2
fi
if [[ ! -s $reference ]]; then
  echo "reference is missing or empty: $reference" >&2
  exit 20
fi
current_reference_sha=$(sha256sum "$reference" | cut -d ' ' -f 1)

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [[ -z $metrics_script ]]; then
  metrics_script="$script_dir/../scripts/summarize_alignments.py"
fi

mkdir -p "$staging_root" "$scratch_root"
final_bam="$staging_root/$run.mapped.bam"
final_bai="$final_bam.bai"
final_sha="$final_bam.sha256"
final_metrics="$staging_root/$run.metrics.tsv"
final_status="$staging_root/$run.status.json"

artifacts_valid() {
  [[ -s $final_bam && -s $final_bai && -s $final_sha && -s $final_metrics && -s $final_status ]] || return 1
  STATUS_PATH=$final_status RUN_VALUE=$run REF_SHA_VALUE=$current_reference_sha SHA_PATH=$final_sha \
    python -c 'import json, os, pathlib, re, sys; s=json.loads(pathlib.Path(os.environ["STATUS_PATH"]).read_text()); p=pathlib.Path(os.environ["SHA_PATH"]).read_text().split(); ok=len(p)==2 and re.fullmatch(r"[0-9a-f]{64}",p[0]) and p[1].lstrip("*")==os.environ["RUN_VALUE"]+".mapped.bam" and s.get("run_accession")==os.environ["RUN_VALUE"] and s.get("status")=="success" and s.get("reference_sha256")==os.environ["REF_SHA_VALUE"] and s.get("bam_sha256")==p[0]; sys.exit(0 if ok else 1)' >/dev/null 2>&1 || return 1
  (cd "$staging_root" && sha256sum -c "$(basename "$final_sha")" >/dev/null 2>&1) || return 1
  samtools quickcheck "$final_bam" >/dev/null 2>&1 || return 1
  samtools idxstats "$final_bam" >/dev/null 2>&1 || return 1
  METRICS_PATH=$final_metrics RUN_VALUE=$run python -c 'import csv, os, pathlib, sys; rows=list(csv.DictReader(pathlib.Path(os.environ["METRICS_PATH"]).open(newline=""),delimiter="\t")); required=("distinct_mapped_templates","alignment_records","primary_alignments","secondary_alignments","supplementary_alignments","multi_reference_templates"); ok=len(rows)==1 and rows[0].get("run_accession")==os.environ["RUN_VALUE"]; ok=ok and all(rows[0].get(k," ").isdigit() for k in required); sys.exit(0 if ok else 1)' >/dev/null 2>&1
}

if artifacts_valid; then
  exit 0
fi

work_dir=$(mktemp -d "$scratch_root/$run.XXXXXXXX")
token="tmp.$$"
temp_bam="$staging_root/$run.mapped.bam.$token"
temp_bai="$temp_bam.bai"
temp_sha="$staging_root/$run.mapped.bam.sha256.$token"
temp_metrics="$staging_root/$run.metrics.tsv.$token"
temp_status="$staging_root/$run.status.json.$token"
current_stage="initializing"
bam_digest=""
started_at=$(date -u +%Y-%m-%dT%H:%M:%SZ)
observed_layout="not_checked"
error_category="initialization_failure"
retryable=false
failure_exit=20
raw_exit_code=0

write_status() {
  local status=$1
  local exit_code=$2
  STATUS_VALUE=$status EXIT_VALUE=$exit_code RAW_EXIT_VALUE=$raw_exit_code STAGE_VALUE=$current_stage \
    RUN_VALUE=$run LAYOUT_VALUE=$layout PRESET_VALUE=$preset REF_VALUE=$reference \
    REF_SHA_VALUE=$current_reference_sha BAM_SHA_VALUE=$bam_digest \
    STARTED_VALUE=$started_at FINISHED_VALUE="$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    ERROR_VALUE=$error_category RETRY_VALUE=$retryable OBSERVED_VALUE=$observed_layout \
    CPUS_VALUE=$cpus MEMORY_VALUE=$memory_mb DISK_VALUE=$disk_kib EXPECTED_VALUE=$expected_bytes \
    MINIMAP_VALUE="$(minimap2 --version 2>/dev/null | head -n 1 || true)" \
    SAMTOOLS_VALUE="$(samtools --version 2>/dev/null | head -n 1 || true)" \
    python -c 'import json, os, sys; run=os.environ["RUN_VALUE"]; preset=os.environ["PRESET_VALUE"]; cpus=int(os.environ["CPUS_VALUE"]); json.dump({"run_accession": run, "status": os.environ["STATUS_VALUE"], "exit_code": int(os.environ["EXIT_VALUE"]), "raw_exit_code": int(os.environ["RAW_EXIT_VALUE"]), "stage": os.environ["STAGE_VALUE"], "error_category": os.environ["ERROR_VALUE"], "retryable": os.environ["RETRY_VALUE"]=="true", "started_at": os.environ["STARTED_VALUE"], "finished_at": os.environ["FINISHED_VALUE"], "declared_layout": os.environ["LAYOUT_VALUE"], "observed_layout": os.environ["OBSERVED_VALUE"], "preset": preset, "reference": os.path.basename(os.environ["REF_VALUE"]), "reference_sha256": os.environ["REF_SHA_VALUE"], "bam_sha256": os.environ["BAM_SHA_VALUE"], "resources": {"cpus": cpus, "memory_mb": int(os.environ["MEMORY_VALUE"]), "disk_kib": int(os.environ["DISK_VALUE"]), "expected_bytes": int(os.environ["EXPECTED_VALUE"])}, "commands": {"prefetch": ["prefetch","--max-size","u","--output-directory","<scratch>/sra",run], "fasterq_dump": ["fasterq-dump","--split-3","--size-check","off","-e",str(cpus),"-O","<scratch>/fastq","<sra>"], "minimap2": ["minimap2","-ax",preset,"--secondary=yes","-N","5","-p","0","-t",str(cpus),"-R",f"@RG\\tID:{run}\\tSM:{run}","<reference>","<reads>"]}, "tools": {"minimap2": os.environ["MINIMAP_VALUE"], "samtools": os.environ["SAMTOOLS_VALUE"]}}, sys.stdout, indent=2, sort_keys=True); print()' >"$temp_status"
}

cleanup() {
  local exit_code=$?
  if ((exit_code != 0)); then
    set +e
    raw_exit_code=$exit_code
    write_status failed "$failure_exit"
    mv -f "$temp_status" "$final_status"
  fi
  rm -rf "$work_dir"
  rm -f "$temp_bam" "$temp_bai" "$temp_sha" "$temp_metrics" "$temp_status"
  trap - EXIT
  if ((exit_code != 0)); then
    exit "$failure_exit"
  fi
  exit 0
}
trap cleanup EXIT

current_stage="download"
error_category="download_failure"
retryable=true
failure_exit=10
mkdir -p "$work_dir/sra" "$work_dir/fastq" "$work_dir/bam"
prefetch --max-size u --output-directory "$work_dir/sra" "$run"
sra_path="$work_dir/sra/$run/$run.sra"
[[ -f $sra_path ]] || sra_path="$work_dir/sra/$run"

current_stage="fastq"
error_category="input_materialization_failure"
fasterq-dump --split-3 --size-check off -e "$cpus" -O "$work_dir/fastq" "$sra_path"

shopt -s nullglob
read_one="$work_dir/fastq/${run}_1.fastq"
read_two="$work_dir/fastq/${run}_2.fastq"
orphan="$work_dir/fastq/${run}.fastq"
parts=()
current_stage="layout_validation"
error_category="input_validation_failure"
retryable=false
failure_exit=20
has_one=false; [[ -s $read_one ]] && has_one=true
has_two=false; [[ -s $read_two ]] && has_two=true
has_orphan=false; [[ -s $orphan ]] && has_orphan=true
if [[ $has_one == true && $has_two == true ]]; then
  observed_layout=PE
  [[ $has_orphan == true ]] && observed_layout=PE_with_orphans
elif [[ $has_one == true ]]; then
  observed_layout=SE_from_mate1
  [[ $has_orphan == true ]] && observed_layout=mixed_unpaired
elif [[ $has_two == true ]]; then
  observed_layout=SE_from_mate2
  [[ $has_orphan == true ]] && observed_layout=mixed_unpaired
elif [[ $has_orphan == true ]]; then
  observed_layout=SE
else
  echo "fasterq-dump produced no nonempty FASTQ files" >&2
  exit 20
fi
read_group="@RG\\tID:${run}\\tSM:${run}"

map_reads() {
  local label=$1
  shift
  local part="$work_dir/bam/$label.bam"
  minimap2 -ax "$preset" --secondary=yes -N 5 -p 0 -t "$cpus" -R "$read_group" "$reference" "$@" \
    | samtools view -b -F 4 -@ "$cpus" -o "$part" -
  parts+=("$part")
}

current_stage="mapping"
error_category="mapping_failure"
if [[ -s $read_one && -s $read_two ]]; then
  map_reads paired "$read_one" "$read_two"
else
  [[ -s $read_one ]] && map_reads mate1_unpaired "$read_one"
  [[ -s $read_two ]] && map_reads mate2_unpaired "$read_two"
fi
if [[ -s $orphan ]]; then
  map_reads orphan "$orphan"
fi
for fastq in "$work_dir/fastq"/*.fastq; do
  [[ $fastq == "$read_one" || $fastq == "$read_two" || $fastq == "$orphan" ]] && continue
  map_reads "extra_${#parts[@]}" "$fastq"
done
if ((${#parts[@]} == 0)); then
  echo "fasterq-dump produced no nonempty FASTQ files" >&2
  exit 30
fi

current_stage="sorting"
error_category="bam_validation_failure"
merged="$work_dir/bam/merged.bam"
samtools merge -f "$merged" "${parts[@]}"
samtools sort -@ "$cpus" -T "$work_dir/sort" -o "$temp_bam" "$merged"
samtools index "$temp_bam"
samtools quickcheck "$temp_bam"
samtools idxstats "$temp_bam" >/dev/null

current_stage="metrics"
error_category="metrics_failure"
samtools view -h "$temp_bam" | python "$metrics_script" --run "$run" --output "$temp_metrics"
digest=$(sha256sum "$temp_bam" | cut -d ' ' -f 1)
bam_digest=$digest
printf '%s  %s\n' "$digest" "$(basename "$final_bam")" >"$temp_sha"
current_stage="complete"
error_category="none"
retryable=false
raw_exit_code=0
write_status success 0

current_stage="publish"
mv -f "$temp_bam" "$final_bam"
mv -f "$temp_bai" "$final_bai"
mv -f "$temp_sha" "$final_sha"
mv -f "$temp_metrics" "$final_metrics"
mv -f "$temp_status" "$final_status"
