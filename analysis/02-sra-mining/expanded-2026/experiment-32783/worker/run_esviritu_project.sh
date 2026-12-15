#!/usr/bin/env bash
set -euo pipefail

run=""; layout=""; original_spots=0; original_reads=0; base_count=0; passes=""
database_dir=""; filter_dir=""; results_root=""; staging_root=""
image_sha256=""; pangenome_sha256=""; filter_sha256=""; fastq_ftp=""
scratch_root="${_CONDOR_SCRATCH_DIR:-${TMPDIR:-/tmp}}"
tool_root=""
cpus="${REQUEST_CPUS:-4}"; memory_mb=0; disk_kib=0; expected_bytes=0

while (($#)); do
  case "$1" in
    --run) run=$2; shift 2;; --layout) layout=$2; shift 2;;
    --original-spots) original_spots=$2; shift 2;; --original-reads) original_reads=$2; shift 2;;
    --base-count) base_count=$2; shift 2;; --passes) passes=$2; shift 2;;
    --database-dir) database_dir=$2; shift 2;; --filter-dir) filter_dir=$2; shift 2;;
    --results-root) results_root=$2; shift 2;; --staging-root) staging_root=$2; shift 2;;
    --image-sha256) image_sha256=$2; shift 2;; --pangenome-sha256) pangenome_sha256=$2; shift 2;;
    --filter-sha256) filter_sha256=$2; shift 2;; --scratch-root) scratch_root=$2; shift 2;;
    --cpus) cpus=$2; shift 2;; --memory-mb) memory_mb=$2; shift 2;;
    --disk-kib) disk_kib=$2; shift 2;; --expected-bytes) expected_bytes=$2; shift 2;;
    --fastq-ftp) fastq_ftp=$2; shift 2;; --tool-root) tool_root=$2; shift 2;;
    *) echo "unknown argument: $1" >&2; exit 2;;
  esac
done

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[[ -n $tool_root ]] || tool_root=$(cd "$script_dir/.." && pwd)
validator="$tool_root/scripts/validate_esviritu_lge_archive.py"
damage_script="$tool_root/scripts/summarize_esviritu_bam.py"
export PYTHONPATH="$tool_root/src${PYTHONPATH:+:$PYTHONPATH}"

if [[ -z $run || -z $layout || -z $passes || -z $database_dir || -z $filter_dir || \
      -z $results_root || -z $staging_root || -z $image_sha256 || -z $pangenome_sha256 || \
      -z $filter_sha256 || -z $fastq_ftp ]]; then
  echo "missing required project EsViritu worker argument" >&2; exit 2
fi
[[ $run =~ ^ERR[0-9]+$ ]] || { echo "invalid run accession: $run" >&2; exit 2; }
[[ $layout == SE || $layout == PE ]] || { echo "layout must be SE or PE" >&2; exit 2; }
[[ $passes == sensitivity,host_filtered ]] || { echo "invalid pass set" >&2; exit 2; }
for value in "$original_spots" "$original_reads" "$base_count" "$cpus" "$memory_mb" "$disk_kib" "$expected_bytes"; do
  [[ $value =~ ^[0-9]+$ ]] || { echo "numeric arguments must be nonnegative integers" >&2; exit 2; }
done
((original_spots > 0 && original_reads > 0 && base_count > 0 && cpus > 0)) || exit 2
[[ $image_sha256 =~ ^[0-9a-f]{64}$ && $pangenome_sha256 =~ ^[0-9a-f]{64}$ && $filter_sha256 =~ ^[0-9a-f]{64}$ ]] || exit 2
case "$results_root" in "$staging_root"/*) ;; *) echo "results root must be within staging root" >&2; exit 2;; esac
[[ -f $validator && -f $damage_script ]] || { echo "transferred analysis tools are missing" >&2; exit 20; }

pangenome="$database_dir/virus_pathogen_database.fna"
metadata="$database_dir/virus_pathogen_database.all_metadata.tsv"
[[ -s $pangenome && -s $pangenome.fai && -s $metadata && -s $database_dir/asset.sha256 ]] || exit 20
grep -Eq "^${pangenome_sha256}[[:space:]]+\*?virus_pathogen_database\.fna$" "$database_dir/asset.sha256" || exit 20
[[ -s $filter_dir/filter_seqs.fna && -s $filter_dir/filter_seqs.fna.sha256 ]] || exit 20
grep -Eq "^${filter_sha256}[[:space:]]+\*?filter_seqs\.fna$" "$filter_dir/filter_seqs.fna.sha256" || exit 20

mkdir -p "$results_root" "$scratch_root"
work_dir=""
publish_tmp=""
cleanup() {
  local rc=$?
  set +e
  [[ -z $work_dir || ! -d $work_dir ]] || rm -rf "$work_dir"
  [[ -z $publish_tmp || ! -d $publish_tmp ]] || rm -rf "$publish_tmp"
  trap - EXIT
  exit "$rc"
}
trap cleanup EXIT

entry_paths() {
  local pass=$1
  archive="$results_root/$run.$pass.esviritu-lge.tar.gz"
  checksum="$archive.sha256"
  status="$results_root/$run.$pass.status.json"
}

entry_valid() {
  local pass=$1
  entry_paths "$pass"
  [[ -s $archive && -s $checksum && -s $status ]] || return 1
  python "$validator" --archive "$archive" --checksum "$checksum" --status "$status" >/dev/null 2>&1
}

sensitivity_valid=false; host_filtered_valid=false
entry_valid sensitivity && sensitivity_valid=true
entry_valid host_filtered && host_filtered_valid=true

write_run_marker() {
  local temporary="$results_root/.$run.esviritu-project.status.json.$$"
  OUT_VALUE="$temporary" RUN_VALUE=$run RESULTS_VALUE=$results_root python -c '
import json, os, pathlib
run=os.environ["RUN_VALUE"]; root=pathlib.Path(os.environ["RESULTS_VALUE"]); entries={}
for p in ("sensitivity","host_filtered"):
 s=json.loads((root/f"{run}.{p}.status.json").read_text())
 entries[p]={"archive":s["archive"],"archive_sha256":s["archive_sha256"],"state":s["state"]}
pathlib.Path(os.environ["OUT_VALUE"]).write_text(json.dumps({"run_accession":run,"state":"complete","entries":entries},indent=2,sort_keys=True)+"\n")
'
  mv -f "$temporary" "$results_root/$run.esviritu-project.status.json"
}

if [[ $sensitivity_valid == true && $host_filtered_valid == true ]]; then
  write_run_marker
  trap - EXIT
  exit 0
fi

work_dir=$(mktemp -d "$scratch_root/$run.esviritu-project.XXXXXXXX")
mkdir -p "$work_dir/sra" "$work_dir/fastq" "$work_dir/passes"
prefetch --max-size u --output-directory "$work_dir/sra" "$run"
sra_path="$work_dir/sra/$run/$run.sra"
[[ -f $sra_path ]] || sra_path="$work_dir/sra/$run"
fasterq-dump --split-3 -e "$cpus" -O "$work_dir/fastq" "$sra_path"

source_fastqs=()
for candidate in "$work_dir/fastq/$run.fastq" "$work_dir/fastq/${run}_1.fastq" "$work_dir/fastq/${run}_2.fastq"; do
  [[ -s $candidate ]] && source_fastqs+=("$candidate")
done
((${#source_fastqs[@]} > 0)) || { echo "SRA materialization produced no reads" >&2; exit 20; }
for fastq in "${source_fastqs[@]}"; do
  lines=$(wc -l <"$fastq")
  ((lines % 4 == 0)) || { echo "malformed FASTQ: $fastq" >&2; exit 20; }
done
materialized_reads=$(awk 'END {print NR/4}' "${source_fastqs[@]}")
[[ $materialized_reads == "$original_reads" ]] || {
  echo "materialized read count $materialized_reads differs from manifest $original_reads" >&2; exit 20;
}

length_counts="$work_dir/read-length-counts.tsv"
awk 'NR % 4 == 2 {counts[length($0)]++} END {for (read_length in counts) print read_length, counts[read_length]}' \
  "${source_fastqs[@]}" | sort -n >"$length_counts"
median_length=$(awk -v target="$(((original_reads + 1) / 2))" '{seen += $2; if (seen >= target) {print $1; exit}}' "$length_counts")
[[ $median_length =~ ^[0-9]+$ ]] || exit 20
((median_length >= 30)) || {
  printf '{"run_accession":"%s","state":"read_length_ineligible","median_read_length":%s}\n' "$run" "$median_length" \
    >"$results_root/$run.esviritu-project.status.json"; exit 0;
}
min_align_length=$((median_length * 9 / 10))
((min_align_length < 30)) && min_align_length=30
((min_align_length > 70)) && min_align_length=70

read_args=(); read_format=unpaired; observed_materialization="single"
orphan="$work_dir/fastq/$run.fastq"; mate1="$work_dir/fastq/${run}_1.fastq"; mate2="$work_dir/fastq/${run}_2.fastq"
if [[ -s $mate1 && -s $mate2 && ! -s $orphan ]]; then
  read_args=("$mate1" "$mate2"); read_format=paired; observed_materialization="paired"
elif ((${#source_fastqs[@]} == 1)); then
  read_args=("${source_fastqs[0]}")
  [[ ${source_fastqs[0]} == "$orphan" ]] && observed_materialization="single_or_orphan"
else
  combined="$work_dir/fastq/$run.all-unpaired.fastq"
  cat "${source_fastqs[@]}" >"$combined"
  read_args=("$combined"); read_format=unpaired; observed_materialization="paired_with_orphans_as_unpaired"
fi

create_empty_damage() {
  local root=$1 screen
  for screen in raw coordinate_deduplicated; do
    mkdir -p "$root/damage/$screen"
    printf '{"screen":"%s","record_counts":{"total":0,"included_primary":0},"accessions":{},"assemblies":{}}\n' "$screen" >"$root/damage/$screen/summary.json"
    printf 'entity_type\tentity_id\tscreen\tend\tposition\treference_base\tread_base\tcount\topportunities\tfrequency\n' >"$root/damage/$screen/terminal-substitutions.tsv"
    printf 'accession\tassembly\tscreen\tincluded_alignments\tdistinct_templates\teligible_5p_alignments\teligible_3p_alignments\n' >"$root/damage/$screen/accession-summary.tsv"
  done
}

run_damage() {
  local bam=$1 entry=$2
  mapfile -t references < <(samtools view -H "$bam" | awk -F '\t' '$1=="@SQ" {for(i=2;i<=NF;i++) if($i~/^SN:/){sub(/^SN:/,"",$i); print $i}}')
  ((${#references[@]} > 0)) || { echo "final BAM has no reference sequences" >&2; exit 30; }
  subset="$work_dir/referenced.fasta"
  samtools faidx "$pangenome" "${references[@]}" >"$subset"
  reference_list="$work_dir/references.txt"; printf '%s\n' "${references[@]}" >"$reference_list"
  metadata_subset="$work_dir/referenced-metadata.tsv"
  awk -F '\t' 'NR==FNR {wanted[$1]=1; next} FNR==1 || ($1 in wanted)' "$reference_list" "$metadata" >"$metadata_subset"
  mkdir -p "$entry/damage/raw" "$entry/damage/coordinate_deduplicated"
  python "$damage_script" --bam "$bam" --reference "$subset" --metadata "$metadata_subset" \
    --output-dir "$entry/damage/raw" --layout "$layout" --screen raw
  namesort="$work_dir/namesort.bam"; fixmate="$work_dir/fixmate.bam"; coordsort="$work_dir/coordsort.bam"; dedup="$work_dir/dedup.bam"
  samtools sort -n -@ "$cpus" -o "$namesort" "$bam"
  samtools fixmate -m "$namesort" "$fixmate"
  samtools sort -@ "$cpus" -o "$coordsort" "$fixmate"
  samtools markdup -r "$coordsort" "$dedup"
  samtools index "$dedup"
  python "$damage_script" --bam "$dedup" --reference "$subset" --metadata "$metadata_subset" \
    --output-dir "$entry/damage/coordinate_deduplicated" --layout "$layout" --screen coordinate_deduplicated
}

publish_pass() {
  local pass=$1 filter_value=False
  [[ $pass == host_filtered ]] && filter_value=True
  local sample="${run}_${pass}" pass_work="$work_dir/passes/$pass" output_root
  mkdir -p "$pass_work"; output_root="$pass_work/results"
  command=(EsViritu -r "${read_args[@]}" -s "$sample" -o results -p "$read_format" -t "$cpus" -q False -f "$filter_value")
  [[ $filter_value == True ]] && command+=(--filter_dir "$filter_dir")
  command+=(--db "$database_dir" -wd "$pass_work" --temp "$output_root/${sample}_temp" --keep True --dedup False --min-align-length "$min_align_length")
  set +e
  "${command[@]}" >"$pass_work/esviritu.log" 2>&1
  pass_rc=$?
  set -e
  state=complete
  if ((pass_rc != 0)); then
    if ((pass_rc == 1)) && grep -q 'No reads aligned after' "$pass_work/esviritu.log"; then
      state=no_hits; mkdir -p "$output_root"
      printf 'sample_ID\tName\tdescription\tLength\tSegment\tAccession\tAssembly\tAsm_length\tkingdom\tphylum\ttclass\torder\tfamily\tgenus\tspecies\tsubspecies\tadj_taxonomy\tRPKMF\tread_count\tcovered_bases\tmean_coverage\tavg_read_identity\tconsensus_ref_identity\tPi\tfiltered_reads_in_sample\n' >"$output_root/$sample.detected_virus.info.tsv"
    else
      cat "$pass_work/esviritu.log" >&2; return "$pass_rc"
    fi
  fi

  entry="$work_dir/package/$sample"; mkdir -p "$entry"
  cp "$pass_work/esviritu.log" "$entry/esviritu.log"
  while IFS= read -r -d '' source; do
    relative=${source#"$output_root/"}
    [[ $relative == *"_temp/"* || $relative == *.bam || $relative == *.bai ]] && continue
    mkdir -p "$entry/$(dirname "$relative")"; cp "$source" "$entry/$relative"
  done < <(find "$output_root" -type f -print0)

  bam_relative=""; bam_sha=""; bai_sha=""
  if [[ $state == complete ]]; then
    bam="$output_root/${sample}_temp/$sample.third.filt.sorted.bam"; bai="$bam.bai"
    [[ -s $bam && -s $bai ]] || { echo "EsViritu final BAM/index missing" >&2; exit 30; }
    samtools quickcheck -v "$bam"
    samtools idxstats "$bam" >/dev/null
    mkdir -p "$entry/${sample}_temp"
    cp "$bam" "$entry/${sample}_temp/$(basename "$bam")"; cp "$bai" "$entry/${sample}_temp/$(basename "$bai")"
    bam_relative="${sample}_temp/$(basename "$bam")"
    bam_sha=$(sha256sum "$entry/$bam_relative" | cut -d ' ' -f 1)
    bai_sha=$(sha256sum "$entry/$bam_relative.bai" | cut -d ' ' -f 1)
    run_damage "$entry/$bam_relative" "$entry"
  else
    create_empty_damage "$entry"
  fi

  MANIFEST_PATH="$entry/manifest.json" RUN_VALUE=$run PASS_VALUE=$pass SAMPLE_VALUE=$sample STATE_VALUE=$state \
    BAM_VALUE=$bam_relative BAM_SHA_VALUE=$bam_sha BAI_SHA_VALUE=$bai_sha IMAGE_VALUE=$image_sha256 DB_VALUE=$pangenome_sha256 FILTER_VALUE=$filter_sha256 \
    SPOTS_VALUE=$original_spots READS_VALUE=$original_reads BASES_VALUE=$base_count MEDIAN_VALUE=$median_length MIN_ALIGN_VALUE=$min_align_length \
    MATERIALIZATION_VALUE=$observed_materialization READ_FORMAT_VALUE=$read_format python -c '
import json, os, pathlib
def nullable(value): return value or None
p={"run_accession":os.environ["RUN_VALUE"],"pass":os.environ["PASS_VALUE"],"sample":os.environ["SAMPLE_VALUE"],"state":os.environ["STATE_VALUE"],"bam":nullable(os.environ["BAM_VALUE"]),"bam_sha256":nullable(os.environ["BAM_SHA_VALUE"]),"bai_sha256":nullable(os.environ["BAI_SHA_VALUE"]),"assets":{"image_sha256":os.environ["IMAGE_VALUE"],"pangenome_sha256":os.environ["DB_VALUE"],"filter_sha256":os.environ["FILTER_VALUE"]},"denominators":{"original_spots":int(os.environ["SPOTS_VALUE"]),"original_reads":int(os.environ["READS_VALUE"]),"base_count":int(os.environ["BASES_VALUE"])},"read_lengths":{"median":int(os.environ["MEDIAN_VALUE"]),"minimum_alignment":int(os.environ["MIN_ALIGN_VALUE"])},"materialization":os.environ["MATERIALIZATION_VALUE"],"esviritu_read_format":os.environ["READ_FORMAT_VALUE"],"flags":{"quality_filter":False,"host_filter":os.environ["PASS_VALUE"]=="host_filtered","keep":True,"dedup":False}}
pathlib.Path(os.environ["MANIFEST_PATH"]).write_text(json.dumps(p,indent=2,sort_keys=True)+"\n")'

  publish_tmp=$(mktemp -d "$results_root/.$run.$pass.publish.XXXXXXXX")
  final_name="$run.$pass.esviritu-lge.tar.gz"; temp_archive="$publish_tmp/$final_name"
  tar -czf "$temp_archive" -C "$work_dir/package" "$sample"
  archive_sha=$(sha256sum "$temp_archive" | cut -d ' ' -f 1)
  printf '%s  %s\n' "$archive_sha" "$final_name" >"$temp_archive.sha256"
  STATUS_PATH="$publish_tmp/$run.$pass.status.json" RUN_VALUE=$run PASS_VALUE=$pass STATE_VALUE=$state ARCHIVE_VALUE=$final_name ARCHIVE_SHA_VALUE=$archive_sha python -c '
import json,os,pathlib
pathlib.Path(os.environ["STATUS_PATH"]).write_text(json.dumps({"run_accession":os.environ["RUN_VALUE"],"pass":os.environ["PASS_VALUE"],"state":os.environ["STATE_VALUE"],"archive":os.environ["ARCHIVE_VALUE"],"archive_sha256":os.environ["ARCHIVE_SHA_VALUE"]},indent=2,sort_keys=True)+"\n")'
  python "$validator" --archive "$temp_archive" --checksum "$temp_archive.sha256" --status "$publish_tmp/$run.$pass.status.json" >/dev/null
  mv -f "$temp_archive" "$results_root/$final_name"
  mv -f "$temp_archive.sha256" "$results_root/$final_name.sha256"
  mv -f "$publish_tmp/$run.$pass.status.json" "$results_root/$run.$pass.status.json"
  rmdir "$publish_tmp"; publish_tmp=""
}

[[ $sensitivity_valid == true ]] || publish_pass sensitivity
[[ $host_filtered_valid == true ]] || publish_pass host_filtered
entry_valid sensitivity && entry_valid host_filtered || { echo "published entries failed validation" >&2; exit 30; }
write_run_marker

trap - EXIT
rm -rf "$work_dir"; work_dir=""
exit 0
