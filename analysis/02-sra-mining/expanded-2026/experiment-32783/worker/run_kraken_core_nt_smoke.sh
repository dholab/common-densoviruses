#!/usr/bin/env bash
set -euo pipefail

run=""; database_id=""; original_reads=0; base_count=0; db_source=""; db_lock=""; results_root=""
scratch_root="${_CONDOR_SCRATCH_DIR:-${TMPDIR:-/tmp}}"; container_sha256=""; cpus="${REQUEST_CPUS:-8}"; tool_root=""
preverified_db=""; method_file=""; attempt_result=""; shard_id="smoke"; database_copy_timing=""; partial_root=""
scratch_margin_bytes=$((20 * 1024 * 1024 * 1024))
while (($#)); do
  case "$1" in
    --run) run=$2; shift 2;; --database-id) database_id=$2; shift 2;;
    --original-reads) original_reads=$2; shift 2;;
    --base-count) base_count=$2; shift 2;; --db-source) db_source=$2; shift 2;;
    --db-lock) db_lock=$2; shift 2;; --results-root) results_root=$2; shift 2;;
    --scratch-root) scratch_root=$2; shift 2;; --container-sha256) container_sha256=$2; shift 2;;
    --cpus) cpus=$2; shift 2;; --tool-root) tool_root=$2; shift 2;;
    --scratch-margin-bytes) scratch_margin_bytes=$2; shift 2;;
    --preverified-db) preverified_db=$2; shift 2;; --method-file) method_file=$2; shift 2;;
    --attempt-result) attempt_result=$2; shift 2;; --shard-id) shard_id=$2; shift 2;;
    --database-copy-timing) database_copy_timing=$2; shift 2;; --partial-root) partial_root=$2; shift 2;;
    *) echo "unknown argument: $1" >&2; exit 2;;
  esac
done
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[[ -n $tool_root ]] || tool_root=$(cd "$script_dir/.." && pwd)
[[ -n $partial_root ]] || partial_root=$results_root
validator="$tool_root/scripts/validate_kraken_core_nt_archive.py"
export PYTHONPATH="$tool_root/src${PYTHONPATH:+:$PYTHONPATH}"

[[ $run =~ ^ERR[0-9]+$ ]] || { echo "invalid run accession" >&2; exit 2; }
[[ $database_id =~ ^[a-z0-9]+(-[a-z0-9]+)*$ ]] || { echo "invalid database id" >&2; exit 2; }
for value in "$original_reads" "$base_count" "$cpus" "$scratch_margin_bytes"; do [[ $value =~ ^[0-9]+$ ]] || exit 2; done
((original_reads > 0 && base_count > 0 && cpus > 0)) || exit 2
[[ -s $db_lock && -d $results_root && -d $scratch_root && -d $partial_root && -f $validator ]] || exit 20
if [[ -n $preverified_db ]]; then [[ -d $preverified_db && -s $method_file ]] || exit 50; else [[ -d $db_source ]] || exit 20; fi
[[ $container_sha256 =~ ^[0-9a-f]{64}$ ]] || exit 2

expected_args=()
expected_method_id=""
if [[ -n $method_file ]]; then
  mapfile -t method_values < <(METHOD_FILE="$method_file" python -c 'import json,os; p=json.load(open(os.environ["METHOD_FILE"])); print(p["method_id"]); print(p["database_lock_sha256"]); print(p["container_sha256"]); print(p["database_id"])')
  expected_method_id=${method_values[0]}; expected_db_lock=${method_values[1]}; expected_container=${method_values[2]}
  [[ ${method_values[3]} == "$database_id" && $expected_container == "$container_sha256" ]] || exit 50
  expected_args=(--expected-method-id "$expected_method_id" --expected-database-lock-sha256 "$expected_db_lock" --expected-container-sha256 "$expected_container")
fi

status_final="$results_root/$run.$database_id.kraken.status.json"
completion_valid() {
  [[ -s $status_final ]] || return 1
  mapfile -t committed < <(STATUS="$status_final" ROOT="$results_root" python -c '
import json,os,pathlib
s=json.loads(pathlib.Path(os.environ["STATUS"]).read_text()); a=s.get("archive","")
if not a or pathlib.PurePath(a).name != a: raise SystemExit(1)
print(pathlib.Path(os.environ["ROOT"])/a); print(pathlib.Path(os.environ["ROOT"])/(a+".sha256"))') || return 1
  python "$validator" --archive "${committed[0]}" --checksum "${committed[1]}" --status "$status_final" "${expected_args[@]}" >/dev/null 2>&1
}
completion_valid && exit 0

run_timed() {
  local output=$1; shift
  if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$output" "$@"
  else
    printf 'external GNU time unavailable in test/runtime\n' >"$output"
    "$@"
  fi
}

run_lock="$partial_root/.$run.$database_id.kraken.lock"
exec {run_lock_fd}>"$run_lock"
flock -n "$run_lock_fd" || { echo "another worker holds $run_lock" >&2; exit 75; }
work_dir=""; publish_tmp=""
last_stage="startup"; started_at=$(date -u +%Y-%m-%dT%H:%M:%SZ)
cleanup() {
  local rc=$?
  local category=$rc
  set +e
  if [[ ! $category =~ ^(0|10|20|30|40|50|75)$ ]]; then
    case "$last_stage" in
      prefetch|fasterq) category=10;;
      startup) category=50;;
      *) category=30;;
    esac
  fi
  [[ -z $work_dir || ! -d $work_dir ]] || rm -rf "$work_dir"
  [[ -z $publish_tmp || ! -d $publish_tmp ]] || rm -rf "$publish_tmp"
  if [[ -n $attempt_result ]]; then
    ATTEMPT="$attempt_result" RUN="$run" SHARD="$shard_id" STAGE="$last_stage" RC="$category" STARTED="$started_at" python -c 'import datetime,json,os,pathlib; p={"run_accession":os.environ["RUN"],"shard_id":os.environ["SHARD"],"last_stage":os.environ["STAGE"],"exit_code":int(os.environ["RC"]),"started_at":os.environ["STARTED"],"finished_at":datetime.datetime.now(datetime.timezone.utc).isoformat()}; path=pathlib.Path(os.environ["ATTEMPT"]); tmp=path.with_name("."+path.name+".tmp"); tmp.write_text(json.dumps(p,sort_keys=True)+"\n"); tmp.replace(path)'
  fi
  trap - EXIT INT TERM
  exit "$category"
}
trap cleanup EXIT INT TERM
completion_valid && exit 0
if [[ -e $status_final ]]; then
  invalid_status="$partial_root/$(basename "$status_final").invalid.$(date -u +%Y%m%dT%H%M%SZ).$$"
  mv "$status_final" "$invalid_status"
fi

work_dir=$(mktemp -d "$scratch_root/$run.$database_id.kraken.XXXXXXXX")
mkdir -p "$work_dir/sra" "$work_dir/fastq" "$work_dir/package"
db_lock_sha=$(sha256sum "$db_lock" | cut -d ' ' -f 1)
required_db=(hash.k2d opts.k2d taxo.k2d database75mers.kmer_distrib)
db_bytes=0
for name in "${required_db[@]}"; do
  [[ -s $db_source/$name ]] || { echo "missing database file: $name" >&2; exit 20; }
  size=$(stat -c %s "$db_source/$name"); db_bytes=$((db_bytes + size))
done
available_kib=$(df -Pk "$work_dir" | awk 'NR==2 {print $4}')
if [[ -n $preverified_db ]]; then required_kib=$(((4 * base_count + scratch_margin_bytes + 1023) / 1024)); else required_kib=$(((db_bytes + 4 * base_count + scratch_margin_bytes + 1023) / 1024)); fi
((available_kib >= required_kib)) || { echo "insufficient scratch: $available_kib < $required_kib KiB" >&2; exit 40; }

if [[ -n $preverified_db ]]; then
  local_db=$preverified_db
else
  mkdir "$work_dir/db.partial"
  db_sources=(); for name in "${required_db[@]}"; do db_sources+=("$db_source/$name"); done
  last_stage="database_copy"
  run_timed "$work_dir/database-copy.time.txt" cp "${db_sources[@]}" "$work_dir/db.partial/"
  DB_DIR="$work_dir/db.partial" LOCK_PATH="$db_lock" DATABASE_ID="$database_id" python - <<'PY'
import hashlib,json,os,pathlib,sys
root=pathlib.Path(os.environ['DB_DIR']); lock=json.loads(pathlib.Path(os.environ['LOCK_PATH']).read_text())
if lock.get('database') != os.environ['DATABASE_ID']: sys.exit('database identity mismatch')
for name in ('hash.k2d','opts.k2d','taxo.k2d','database75mers.kmer_distrib'):
    spec=lock.get('files',{}).get(name); path=root/name
    if not isinstance(spec,dict) or path.stat().st_size != spec.get('bytes'): sys.exit(f'database size mismatch: {name}')
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''): h.update(chunk)
    if h.hexdigest()!=spec.get('sha256'): sys.exit(f'database checksum mismatch: {name}')
PY
  mv "$work_dir/db.partial" "$work_dir/db"
  local_db="$work_dir/db"
fi

last_stage="prefetch"
prefetch --max-size u --output-directory "$work_dir/sra" "$run"
sra_path="$work_dir/sra/$run/$run.sra"; [[ -f $sra_path ]] || sra_path="$work_dir/sra/$run"
last_stage="fasterq"
fasterq-dump --split-3 --size-check off -e "$cpus" -O "$work_dir/fastq" "$sra_path"
fastq="$work_dir/fastq/$run.fastq"
[[ -s $fastq ]] || { echo "expected one nonempty single-end FASTQ" >&2; exit 20; }
[[ ! -s $work_dir/fastq/${run}_1.fastq && ! -s $work_dir/fastq/${run}_2.fastq ]] || { echo "unexpected paired FASTQ" >&2; exit 20; }
read -r observed_reads observed_bases min_length max_length < <(awk 'NR%4==2 {n++; b+=length($0); if(!min||length($0)<min)min=length($0); if(length($0)>max)max=length($0)} END {print n+0,b+0,min+0,max+0}' "$fastq")
[[ $observed_reads == "$original_reads" && $observed_bases == "$base_count" ]] || {
  echo "materialized FASTQ disagrees with manifest: reads=$observed_reads bases=$observed_bases" >&2; exit 20;
}

kraken_version=$(kraken2 --version | head -n1)
bracken_version=$(bracken -v 2>&1 | head -n1)
[[ $kraken_version == "Kraken version 2.1.5" && $bracken_version == "Bracken v3.0.1" ]] || { echo "unexpected tool version" >&2; exit 20; }
method_id=$(CONTAINER="$container_sha256" DB_LOCK="$db_lock_sha" DATABASE_ID="$database_id" KRAKEN="$kraken_version" BRACKEN="$bracken_version" python -c '
import hashlib,json,os
p={"schema":"kraken-method-v1","database_id":os.environ["DATABASE_ID"],"container_sha256":os.environ["CONTAINER"],"database_lock_sha256":os.environ["DB_LOCK"],"kraken_version":os.environ["KRAKEN"],"bracken_package":"3.1--h9948957_0","bracken_version":os.environ["BRACKEN"],"kraken":{"confidence":0.2,"minimum_hit_groups":2},"bracken":{"read_length":75,"rank":"S","threshold":1}}
print(hashlib.sha256(json.dumps(p,sort_keys=True,separators=(",",":")).encode()).hexdigest())')
[[ -z $expected_method_id || $method_id == "$expected_method_id" ]] || { echo "runtime method identity disagreement" >&2; exit 50; }

entry="$work_dir/package/${run}_${database_id//-/_}_kraken"; mkdir -p "$entry"
last_stage="kraken"
run_timed "$entry/kraken.time.txt" kraken2 --db "$local_db" --threads "$cpus" \
  --confidence 0.2 --minimum-hit-groups 2 --report "$entry/classification.kreport" \
  --output "$entry/classification.kraken" "$fastq"
read -r classified unclassified per_read < <(awk -F '\t' '$1=="C"{c++}$1=="U"{u++}END{print c+0,u+0,c+u}' "$entry/classification.kraken")
[[ $per_read == "$observed_reads" && $((classified + unclassified)) == "$observed_reads" ]] || exit 30
report_unclassified=$(awk -F '\t' '$4=="U"{s+=$2}END{print s+0}' "$entry/classification.kreport")
report_classified=$(awk -F '\t' '$4=="R"{s+=$2}END{print s+0}' "$entry/classification.kreport")
[[ $report_unclassified == "$unclassified" && $report_classified == "$classified" ]] || {
  echo "Kraken report/read accounting disagreement" >&2; exit 30;
}

outcome=zero_classified; bracken_state=not_applicable_zero_classified
if ((classified > 0)); then
  last_stage="bracken"
  set +e
  run_timed "$entry/bracken.time.txt" bracken -d "$local_db" -i "$entry/classification.kreport" \
    -o "$entry/classification.bracken" -w "$entry/classification.bracken.kreport" -r 75 -l S -t 1 \
    >"$entry/bracken.stdout.txt" 2>"$entry/bracken.stderr.txt"
  bracken_rc=$?
  set -e
  if ((bracken_rc == 0)); then
    [[ -s $entry/classification.bracken && -s $entry/classification.bracken.kreport ]] || exit 30
    outcome=classified_with_bracken; bracken_state=complete
  elif grep -Eqi 'no reads found|no reads.*level' "$entry/bracken.stderr.txt"; then
    rm -f "$entry/classification.bracken" "$entry/classification.bracken.kreport"
    outcome=classified_no_species_estimate; bracken_state=not_applicable_no_species_estimate
  else
    cat "$entry/bracken.stderr.txt" >&2; exit 30
  fi
fi

METRICS="$entry/metrics.json" RUN="$run" READS="$observed_reads" BASES="$observed_bases" MINLEN="$min_length" MAXLEN="$max_length" C="$classified" U="$unclassified" python -c '
import json,os,pathlib
p={"run_accession":os.environ["RUN"],"input_reads":int(os.environ["READS"]),"input_bases":int(os.environ["BASES"]),"minimum_read_length":int(os.environ["MINLEN"]),"maximum_read_length":int(os.environ["MAXLEN"]),"classified_reads":int(os.environ["C"]),"unclassified_reads":int(os.environ["U"]),"per_read_records":int(os.environ["READS"])}
pathlib.Path(os.environ["METRICS"]).write_text(json.dumps(p,indent=2,sort_keys=True)+"\n")'
MANIFEST="$entry/manifest.json" RUN="$run" DATABASE_ID="$database_id" METHOD="$method_id" LOCK="$db_lock_sha" OUTCOME="$outcome" BRACKEN_STATE="$bracken_state" python -c '
import json,os,pathlib
p={"schema":"kraken-package-v1","run_accession":os.environ["RUN"],"database_id":os.environ["DATABASE_ID"],"method_id":os.environ["METHOD"],"database_lock_sha256":os.environ["LOCK"],"outcome":os.environ["OUTCOME"],"bracken_state":os.environ["BRACKEN_STATE"]}
pathlib.Path(os.environ["MANIFEST"]).write_text(json.dumps(p,indent=2,sort_keys=True)+"\n")'
PROVENANCE="$entry/provenance.json" RUN="$run" DATABASE_ID="$database_id" METHOD="$method_id" LOCK="$db_lock_sha" CONTAINER="$container_sha256" KRAKEN="$kraken_version" BRACKEN="$bracken_version" HOST="$(hostname)" CPUS="$cpus" python -c '
import json,os,pathlib
p={"run_accession":os.environ["RUN"],"database_id":os.environ["DATABASE_ID"],"method_id":os.environ["METHOD"],"database_lock_sha256":os.environ["LOCK"],"container_sha256":os.environ["CONTAINER"],"kraken_version":os.environ["KRAKEN"],"bracken_package":"3.1--h9948957_0","bracken_version":os.environ["BRACKEN"],"hostname":os.environ["HOST"],"commands":{"kraken2":["--threads",int(os.environ.get("CPUS","8")),"--confidence",0.2,"--minimum-hit-groups",2],"bracken":["-r",75,"-l","S","-t",1]}}
pathlib.Path(os.environ["PROVENANCE"]).write_text(json.dumps(p,indent=2,sort_keys=True)+"\n")'
if [[ -n $database_copy_timing && -s $database_copy_timing ]]; then cp "$database_copy_timing" "$entry/database-copy.time.txt"; elif [[ -s $work_dir/database-copy.time.txt ]]; then cp "$work_dir/database-copy.time.txt" "$entry/database-copy.time.txt"; fi
(cd "$entry" && for file in *; do [[ $file == checksums.sha256 || ! -f $file ]] || printf '%s\n' "$file"; done | sort | xargs sha256sum >checksums.sha256)

archive_name="$run.$database_id.kraken-package-v1.${method_id:0:12}.tar.gz"
publish_tmp=$(mktemp -d "$results_root/.$run.publish.XXXXXXXX")
temp_archive="$publish_tmp/$archive_name"
if command -v pigz >/dev/null 2>&1; then tar -I "pigz -p $cpus" -cf "$temp_archive" -C "$work_dir/package" "${run}_${database_id//-/_}_kraken"; else tar -czf "$temp_archive" -C "$work_dir/package" "${run}_${database_id//-/_}_kraken"; fi
archive_sha=$(sha256sum "$temp_archive" | cut -d ' ' -f 1)
printf '%s  %s\n' "$archive_sha" "$archive_name" >"$temp_archive.sha256"
temp_status="$publish_tmp/$run.$database_id.kraken.status.json"
STATUS="$temp_status" RUN="$run" DATABASE_ID="$database_id" METHOD="$method_id" LOCK="$db_lock_sha" OUTCOME="$outcome" ARCHIVE="$archive_name" ARCHIVE_SHA="$archive_sha" INPUT="$observed_reads" C="$classified" U="$unclassified" python -c '
import datetime,json,os,pathlib
p={"schema":"kraken-status-v1","state":"complete","outcome":os.environ["OUTCOME"],"run_accession":os.environ["RUN"],"database_id":os.environ["DATABASE_ID"],"method_id":os.environ["METHOD"],"database_lock_sha256":os.environ["LOCK"],"archive":os.environ["ARCHIVE"],"archive_sha256":os.environ["ARCHIVE_SHA"],"counts":{"input":int(os.environ["INPUT"]),"classified":int(os.environ["C"]),"unclassified":int(os.environ["U"])},"completed_at":datetime.datetime.now(datetime.timezone.utc).isoformat()}
pathlib.Path(os.environ["STATUS"]).write_text(json.dumps(p,indent=2,sort_keys=True)+"\n")'
last_stage="publication"
python "$validator" --archive "$temp_archive" --checksum "$temp_archive.sha256" --status "$temp_status" "${expected_args[@]}" >/dev/null
mv "$temp_archive" "$results_root/$archive_name"
mv "$temp_archive.sha256" "$results_root/$archive_name.sha256"
if ! ln "$temp_status" "$status_final" 2>/dev/null; then
  completion_valid || { echo "competing invalid commit" >&2; exit 30; }
fi
rm -f "$temp_status"; rmdir "$publish_tmp"; publish_tmp=""
completion_valid || exit 30
last_stage="complete"
exit 0
