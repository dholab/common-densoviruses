#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
provisioner="$root/scripts/provision_kraken_database.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fixture="$tmp/fixture"
mkdir -p "$fixture/index" "$tmp/staging"

for name in hash.k2d opts.k2d taxo.k2d database75mers.kmer_distrib; do
  printf '%s fixture\n' "$name" >"$fixture/index/$name"
done
tar -czf "$fixture/k2_viral_fixture.tar.gz" -C "$fixture/index" .
(
  cd "$fixture/index"
  md5sum hash.k2d opts.k2d taxo.k2d database75mers.kmer_distrib
  md5sum ../k2_viral_fixture.tar.gz | sed 's#  ../#  #'
) >"$fixture/viral.md5"

"$provisioner" \
  --database-id viral-fixture \
  --archive-url "file://$fixture/k2_viral_fixture.tar.gz" \
  --publisher-md5-url "file://$fixture/viral.md5" \
  --destination "$tmp/staging/viral-fixture/index" \
  --lock-output "$tmp/viral-fixture-database-lock.json"

LOCK="$tmp/viral-fixture-database-lock.json" DEST="$tmp/staging/viral-fixture/index" python - <<'PY'
import hashlib, json, os
from pathlib import Path
lock=json.loads(Path(os.environ['LOCK']).read_text())
assert lock['schema'] == 'kraken-database-lock-v1'
assert lock['database'] == 'viral-fixture'
assert lock['source']['archive_url'].startswith('file://')
assert lock['source']['publisher_md5_url'].startswith('file://')
assert lock['source']['archive_md5']
assert lock['source']['archive_sha256']
assert Path(lock['source']['database_path']) == Path(os.environ['DEST'])
assert set(lock['files']) == {'hash.k2d','opts.k2d','taxo.k2d','database75mers.kmer_distrib'}
for name, spec in lock['files'].items():
    path=Path(os.environ['DEST'])/name
    assert path.stat().st_size == spec['bytes']
    assert hashlib.sha256(path.read_bytes()).hexdigest() == spec['sha256']
PY

mkdir -p "$fixture/unsafe"
FIXTURE="$fixture" python - <<'PY'
import io, os, tarfile
from pathlib import Path
path=Path(os.environ['FIXTURE'])/'unsafe.tar.gz'
with tarfile.open(path,'w:gz') as tf:
    info=tarfile.TarInfo('../escape')
    payload=b'escape\n'; info.size=len(payload)
    tf.addfile(info,io.BytesIO(payload))
PY
md5sum "$fixture/unsafe.tar.gz" | sed 's#  .*/#  #' >"$fixture/unsafe.md5"
if "$provisioner" \
  --database-id viral-unsafe \
  --archive-url "file://$fixture/unsafe.tar.gz" \
  --publisher-md5-url "file://$fixture/unsafe.md5" \
  --destination "$tmp/staging/viral-unsafe/index" \
  --lock-output "$tmp/viral-unsafe-database-lock.json"; then
  echo 'unsafe archive unexpectedly accepted' >&2
  exit 1
fi
test ! -e "$tmp/staging/viral-unsafe/escape"
test ! -e "$tmp/staging/escape"

echo 'Kraken database provisioner test passed'
