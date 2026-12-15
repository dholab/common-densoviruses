#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
staging_root=""
database_archive="https://zenodo.org/records/17716199/files/esviritu_db_v3.2.4.tar.gz"
database_sha256=""
database_md5="24d85c1ec3cbffff12e921d2f39c91b2"
human_fasta_gz="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz"
human_sha256=""
human_md5="9e6bf6b586bc8954208d1cc1d5f2fc99"
phix_fasta_gz="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/819/615/GCF_000819615.1_ViralProj14015/GCF_000819615.1_ViralProj14015_genomic.fna.gz"
phix_sha256=""
phix_md5="f5d1109dd4fb01f4cd70570c8c9dbef4"
container_image=""
container_sha256=""
apptainer_command="apptainer"

while (($#)); do
  case "$1" in
    --staging-root) staging_root=$2; shift 2 ;;
    --database-archive) database_archive=$2; shift 2 ;;
    --database-sha256) database_sha256=$2; shift 2 ;;
    --human-fasta-gz) human_fasta_gz=$2; shift 2 ;;
    --human-sha256) human_sha256=$2; shift 2 ;;
    --phix-fasta-gz) phix_fasta_gz=$2; shift 2 ;;
    --phix-sha256) phix_sha256=$2; shift 2 ;;
    --container-image) container_image=$2; shift 2 ;;
    --container-sha256) container_sha256=$2; shift 2 ;;
    --apptainer) apptainer_command=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

if [[ -z $staging_root ]]; then
  echo "--staging-root is required; environment variables are intentionally ignored" >&2
  exit 2
fi
if [[ $staging_root != /* || $staging_root == / || $staging_root == /staging || $staging_root == /staging/groups ]]; then
  echo "--staging-root must be a specific absolute directory" >&2
  exit 2
fi
for digest in "$database_sha256" "$human_sha256" "$phix_sha256" "$container_sha256"; do
  if [[ -n $digest && ! $digest =~ ^[0-9a-f]{64}$ ]]; then
    echo "SHA-256 values must be 64 lowercase hexadecimal characters" >&2
    exit 2
  fi
done

mkdir -p "$staging_root"
staging_root=$(cd "$staging_root" && pwd -P)
final_image="$staging_root/container/esviritu-1.3.4.sif"
final_db="$staging_root/db/v3.2.4"
final_filter="$staging_root/filter"
final_provenance="$staging_root/provenance/assets.json"
work_dir=""

cleanup() {
  local exit_code=$?
  if [[ -n $work_dir && -d $work_dir ]]; then
    rm -rf "$work_dir"
  fi
  trap - EXIT
  exit "$exit_code"
}
trap cleanup EXIT

assets_valid() {
  [[ -s $final_image && -s $final_image.sha256 ]] || return 1
  (cd "$(dirname "$final_image")" && sha256sum -c "$(basename "$final_image").sha256" >/dev/null 2>&1) || return 1
  [[ $($apptainer_command exec "$final_image" EsViritu --version 2>/dev/null | grep -E '^[0-9]+\.[0-9]+\.[0-9]+$' | tail -n 1) == 1.3.4 ]] || return 1
  $apptainer_command exec "$final_image" test -s /etc/ssl/certs/ca-certificates.crt || return 1
  $apptainer_command exec "$final_image" prefetch --version 2>/dev/null | grep -q '3\.4\.1' || return 1
  $apptainer_command exec "$final_image" fasterq-dump --version 2>/dev/null | grep -q '3\.4\.1' || return 1
  [[ -s $final_db/asset.sha256 ]] || return 1
  (cd "$final_db" && sha256sum -c asset.sha256 >/dev/null 2>&1) || return 1
  [[ -s $final_db/virus_pathogen_database.fna ]] || return 1
  [[ -s $final_db/virus_pathogen_database.all_metadata.tsv ]] || return 1
  [[ -s $final_db/virus_pathogen_database.mmi ]] || return 1
  [[ -s $final_filter/filter_seqs.fna && -s $final_filter/filter_seqs.fna.sha256 ]] || return 1
  (cd "$final_filter" && sha256sum -c filter_seqs.fna.sha256 >/dev/null 2>&1) || return 1
  [[ -s $final_provenance ]]
}

if assets_valid; then
  printf 'verified existing EsViritu assets at %s\n' "$staging_root"
  trap - EXIT
  exit 0
fi

work_dir=$(mktemp -d "$staging_root/.provision.XXXXXXXX")
mkdir -p "$work_dir/downloads" "$work_dir/extract" "$work_dir/assets/container" \
  "$work_dir/assets/db/v3.2.4" "$work_dir/assets/filter" "$work_dir/assets/provenance"

fetch() {
  local source=$1
  local destination=$2
  if [[ $source =~ ^https?:// ]]; then
    curl --fail --location --retry 3 --retry-delay 5 --output "$destination" "$source"
  elif [[ -s $source ]]; then
    cp "$source" "$destination"
  else
    echo "asset source is missing or empty: $source" >&2
    exit 20
  fi
}

validate_source() {
  local path=$1
  local sha256_value=$2
  local md5_value=$3
  if [[ -n $sha256_value ]]; then
    printf '%s  %s\n' "$sha256_value" "$(basename "$path")" | (cd "$(dirname "$path")" && sha256sum -c - >/dev/null) || {
      echo "SHA-256 mismatch for $path" >&2
      exit 20
    }
  else
    printf '%s  %s\n' "$md5_value" "$(basename "$path")" | (cd "$(dirname "$path")" && md5sum -c - >/dev/null) || {
      echo "MD5 mismatch for $path" >&2
      exit 20
    }
  fi
}

db_archive_path="$work_dir/downloads/esviritu_db_v3.2.4.tar.gz"
fetch "$database_archive" "$db_archive_path"
validate_source "$db_archive_path" "$database_sha256" "$database_md5"
tar -xzf "$db_archive_path" -C "$work_dir/extract"
db_fasta=$(find "$work_dir/extract" -type f -name virus_pathogen_database.fna -print -quit)
if [[ -z $db_fasta ]]; then
  echo "database archive lacks virus_pathogen_database.fna" >&2
  exit 20
fi
db_source=$(dirname "$db_fasta")
for filename in virus_pathogen_database.fna virus_pathogen_database.all_metadata.tsv virus_pathogen_database.mmi; do
  if [[ ! -s $db_source/$filename ]]; then
    echo "database archive lacks required file: $filename" >&2
    exit 20
  fi
  cp "$db_source/$filename" "$work_dir/assets/db/v3.2.4/$filename"
done
(cd "$work_dir/assets/db/v3.2.4" && sha256sum \
  virus_pathogen_database.fna \
  virus_pathogen_database.all_metadata.tsv \
  virus_pathogen_database.mmi >asset.sha256)

human_path="$work_dir/downloads/human.fna.gz"
phix_path="$work_dir/downloads/phix.fna.gz"
fetch "$human_fasta_gz" "$human_path"
validate_source "$human_path" "$human_sha256" "$human_md5"
fetch "$phix_fasta_gz" "$phix_path"
validate_source "$phix_path" "$phix_sha256" "$phix_md5"
gzip -t "$human_path"
gzip -t "$phix_path"
gzip -cd "$human_path" >"$work_dir/assets/filter/filter_seqs.fna"
gzip -cd "$phix_path" >>"$work_dir/assets/filter/filter_seqs.fna"
(cd "$work_dir/assets/filter" && sha256sum filter_seqs.fna >filter_seqs.fna.sha256)

image_path="$work_dir/assets/container/esviritu-1.3.4.sif"
if [[ -n $container_image ]]; then
  fetch "$container_image" "$image_path"
  validate_source "$image_path" "$container_sha256" ""
else
  "$apptainer_command" build "$image_path" "$script_dir/../container/EsViritu.def"
fi
if [[ $($apptainer_command exec "$image_path" EsViritu --version 2>/dev/null | grep -E '^[0-9]+\.[0-9]+\.[0-9]+$' | tail -n 1) != 1.3.4 ]]; then
  echo "container does not report EsViritu 1.3.4" >&2
  exit 20
fi
if ! $apptainer_command exec "$image_path" test -s /etc/ssl/certs/ca-certificates.crt; then
  echo "container lacks the pinned CA certificate bundle" >&2
  exit 20
fi
if ! $apptainer_command exec "$image_path" prefetch --version 2>/dev/null | grep -q '3\.4\.1'; then
  echo "container does not report prefetch 3.4.1" >&2
  exit 20
fi
if ! $apptainer_command exec "$image_path" fasterq-dump --version 2>/dev/null | grep -q '3\.4\.1'; then
  echo "container does not report fasterq-dump 3.4.1" >&2
  exit 20
fi
(cd "$work_dir/assets/container" && sha256sum esviritu-1.3.4.sif >esviritu-1.3.4.sif.sha256)

database_archive_actual=$(sha256sum "$db_archive_path" | cut -d ' ' -f 1)
human_actual=$(sha256sum "$human_path" | cut -d ' ' -f 1)
phix_actual=$(sha256sum "$phix_path" | cut -d ' ' -f 1)
filter_actual=$(sha256sum "$work_dir/assets/filter/filter_seqs.fna" | cut -d ' ' -f 1)
container_actual=$(sha256sum "$image_path" | cut -d ' ' -f 1)
PROVENANCE_PATH="$work_dir/assets/provenance/assets.json" \
  DB_SOURCE=$database_archive DB_SHA=$database_archive_actual \
  HUMAN_SOURCE=$human_fasta_gz HUMAN_SHA=$human_actual \
  PHIX_SOURCE=$phix_fasta_gz PHIX_SHA=$phix_actual \
  FILTER_SHA=$filter_actual CONTAINER_SHA=$container_actual \
  python -c 'import json, os, pathlib; data={"EsViritu":{"version":"1.3.4","oci_manifest_digest":"sha256:e80eacd006de34fee38dbe52095ac7a5764377f5e4e412cdeeec31913ad1bccb","sif_sha256":os.environ["CONTAINER_SHA"]},"sra_toolkit":{"version":"3.4.1"},"database":{"version":"v3.2.4","source":os.environ["DB_SOURCE"],"archive_sha256":os.environ["DB_SHA"]},"human_filter":{"accession":"GCF_009914755.1","source":os.environ["HUMAN_SOURCE"],"compressed_sha256":os.environ["HUMAN_SHA"]},"phix_filter":{"accession":"GCF_000819615.1","source":os.environ["PHIX_SOURCE"],"compressed_sha256":os.environ["PHIX_SHA"]},"combined_filter_sha256":os.environ["FILTER_SHA"]}; pathlib.Path(os.environ["PROVENANCE_PATH"]).write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")'

promote_directory() {
  local source=$1
  local target=$2
  local parent
  parent=$(dirname "$target")
  mkdir -p "$parent"
  local incoming="$target.partial.$$"
  local backup="$target.backup.$$"
  mv "$source" "$incoming"
  if [[ -e $target ]]; then
    mv "$target" "$backup"
  fi
  mv "$incoming" "$target"
  if [[ -e $backup ]]; then
    rm -rf "$backup"
  fi
}

promote_directory "$work_dir/assets/container" "$staging_root/container"
promote_directory "$work_dir/assets/db/v3.2.4" "$final_db"
promote_directory "$work_dir/assets/filter" "$final_filter"
promote_directory "$work_dir/assets/provenance" "$staging_root/provenance"

if ! assets_valid; then
  echo "promoted EsViritu assets failed final validation" >&2
  exit 20
fi
printf 'verified EsViritu 1.3.4 image: %s\n' "$final_image"
printf 'verified EsViritu DB v3.2.4: %s\n' "$final_db"
printf 'verified T2T-CHM13v2.0 + PhiX filter: %s\n' "$final_filter/filter_seqs.fna"
