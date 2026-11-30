#!/usr/bin/env bash
set -euo pipefail

database_id=""; archive_url=""; publisher_md5_url=""; destination=""; lock_output=""
while (($#)); do
  case "$1" in
    --database-id) database_id=$2; shift 2;;
    --archive-url) archive_url=$2; shift 2;;
    --publisher-md5-url) publisher_md5_url=$2; shift 2;;
    --destination) destination=$2; shift 2;;
    --lock-output) lock_output=$2; shift 2;;
    *) echo "unknown argument: $1" >&2; exit 2;;
  esac
done

[[ $database_id =~ ^[a-z0-9]+(-[a-z0-9]+)*$ ]] || { echo 'invalid database id' >&2; exit 2; }
[[ -n $archive_url && -n $publisher_md5_url && $destination == /* && $lock_output == /* ]] || exit 2
[[ ! -e $destination && ! -e $lock_output ]] || { echo 'destination or lock already exists' >&2; exit 20; }

destination_parent=$(dirname "$destination")
lock_parent=$(dirname "$lock_output")
mkdir -p "$destination_parent" "$lock_parent"
work=$(mktemp -d "$destination_parent/.${database_id}.provision.XXXXXXXX")
cleanup() { rm -rf "$work"; }
trap cleanup EXIT INT TERM

archive_name=$(basename "${archive_url%%\?*}")
archive="$work/$archive_name"
publisher_md5="$work/publisher.md5"
curl -fL --retry 3 --retry-delay 2 -o "$archive" "$archive_url"
curl -fL --retry 3 --retry-delay 2 -o "$publisher_md5" "$publisher_md5_url"

expected_archive_md5=$(awk -v name="$archive_name" '{file=$2; sub(/^\*/,"",file); if(file==name){print $1; exit}}' "$publisher_md5")
[[ $expected_archive_md5 =~ ^[0-9a-fA-F]{32}$ ]] || { echo 'publisher manifest lacks archive checksum' >&2; exit 20; }
observed_archive_md5=$(md5sum "$archive" | awk '{print $1}')
[[ ${observed_archive_md5,,} == ${expected_archive_md5,,} ]] || { echo 'archive MD5 mismatch' >&2; exit 20; }

extract_root="$work/index"
mkdir "$extract_root"
ARCHIVE="$archive" EXTRACT_ROOT="$extract_root" python - <<'PY'
import os, pathlib, tarfile
archive=pathlib.Path(os.environ['ARCHIVE'])
root=pathlib.Path(os.environ['EXTRACT_ROOT'])
with tarfile.open(archive, 'r:gz') as handle:
    members=handle.getmembers()
    for member in members:
        path=pathlib.PurePosixPath(member.name)
        if path.is_absolute() or '..' in path.parts or '\\' in member.name:
            raise SystemExit(f'unsafe archive path: {member.name}')
        if not (member.isfile() or member.isdir()):
            raise SystemExit(f'unsafe archive member type: {member.name}')
    handle.extractall(root, filter='data')
PY

required=(hash.k2d opts.k2d taxo.k2d database75mers.kmer_distrib)
for name in "${required[@]}"; do
  [[ -s $extract_root/$name ]] || { echo "missing required database file: $name" >&2; exit 20; }
  expected=$(awk -v name="$name" '{file=$2; sub(/^\*/,"",file); if(file==name){print $1; exit}}' "$publisher_md5")
  [[ $expected =~ ^[0-9a-fA-F]{32}$ ]] || { echo "publisher manifest lacks checksum: $name" >&2; exit 20; }
  observed=$(md5sum "$extract_root/$name" | awk '{print $1}')
  [[ ${observed,,} == ${expected,,} ]] || { echo "publisher MD5 mismatch: $name" >&2; exit 20; }
done

cp "$publisher_md5" "$extract_root/publisher.md5"
lock_tmp="$work/database-lock.json"
DATABASE_ID="$database_id" ARCHIVE_URL="$archive_url" MD5_URL="$publisher_md5_url" \
ARCHIVE="$archive" ARCHIVE_MD5="$observed_archive_md5" DESTINATION="$destination" \
EXTRACT_ROOT="$extract_root" LOCK_TMP="$lock_tmp" python - <<'PY'
import datetime, hashlib, json, os
from pathlib import Path

def sha256(path: Path) -> str:
    value=hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8*1024*1024), b''):
            value.update(chunk)
    return value.hexdigest()

archive=Path(os.environ['ARCHIVE'])
root=Path(os.environ['EXTRACT_ROOT'])
required=('hash.k2d','opts.k2d','taxo.k2d','database75mers.kmer_distrib')
payload={
    'schema':'kraken-database-lock-v1',
    'database':os.environ['DATABASE_ID'],
    'files':{name:{'bytes':(root/name).stat().st_size,'sha256':sha256(root/name)} for name in required},
    'source':{
        'archive_bytes':archive.stat().st_size,
        'archive_md5':os.environ['ARCHIVE_MD5'],
        'archive_name':archive.name,
        'archive_sha256':sha256(archive),
        'archive_url':os.environ['ARCHIVE_URL'],
        'database_path':os.environ['DESTINATION'],
        'publisher_md5_url':os.environ['MD5_URL'],
        'retrieved_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),
    },
}
Path(os.environ['LOCK_TMP']).write_text(json.dumps(payload,indent=2,sort_keys=True)+'\n')
PY

mv "$extract_root" "$destination"
mv "$lock_tmp" "$lock_output"
trap - EXIT INT TERM
rm -rf "$work"
