#!/usr/bin/env bash
set -euo pipefail

experiment_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
provision="$experiment_dir/scripts/provision_esviritu_assets.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

mkdir -p "$tmp/bin" "$tmp/db-source/v3.2.4"
printf '>virus\nACGT\n' >"$tmp/db-source/v3.2.4/virus_pathogen_database.fna"
printf 'metadata\n' >"$tmp/db-source/v3.2.4/virus_pathogen_database.all_metadata.tsv"
printf 'index\n' >"$tmp/db-source/v3.2.4/virus_pathogen_database.mmi"
tar -czf "$tmp/database.tar.gz" -C "$tmp/db-source" v3.2.4

mkdir -p "$tmp/incomplete/v3.2.4"
printf '>virus\nACGT\n' >"$tmp/incomplete/v3.2.4/virus_pathogen_database.fna"
tar -czf "$tmp/incomplete-database.tar.gz" -C "$tmp/incomplete" v3.2.4

printf '>human\nAACCGG\n' | gzip -c >"$tmp/human.fna.gz"
printf '>phix\nTTGGCC\n' | gzip -c >"$tmp/phix.fna.gz"
printf 'fake sif\n' >"$tmp/esviritu.sif"
export FAKE_APPTAINER_LOG="$tmp/apptainer.log"

cat >"$tmp/bin/apptainer" <<'EOF'
#!/usr/bin/env bash
printf '%s\n' "$*" >>"$FAKE_APPTAINER_LOG"
if [[ $1 == exec && $3 == EsViritu && $4 == --version ]]; then
  printf '/usr/local/lib/python3.14/site-packages/EsViritu\n1.3.4\n'
  exit 0
fi
if [[ $1 == exec && $3 == prefetch && $4 == --version ]]; then
  printf 'prefetch : 3.4.1\n'
  exit 0
fi
if [[ $1 == exec && $3 == fasterq-dump && $4 == --version ]]; then
  printf 'fasterq-dump : 3.4.1\n'
  exit 0
fi
if [[ $1 == exec && $3 == test && $4 == -s && $5 == /etc/ssl/certs/ca-certificates.crt ]]; then
  exit 0
fi
echo "unexpected fake apptainer call: $*" >&2
exit 2
EOF
chmod +x "$tmp/bin/apptainer"

sha256_of() { sha256sum "$1" | cut -d ' ' -f 1; }

common_args=(
  --database-archive "$tmp/database.tar.gz"
  --database-sha256 "$(sha256_of "$tmp/database.tar.gz")"
  --human-fasta-gz "$tmp/human.fna.gz"
  --human-sha256 "$(sha256_of "$tmp/human.fna.gz")"
  --phix-fasta-gz "$tmp/phix.fna.gz"
  --phix-sha256 "$(sha256_of "$tmp/phix.fna.gz")"
  --container-image "$tmp/esviritu.sif"
  --container-sha256 "$(sha256_of "$tmp/esviritu.sif")"
  --apptainer "$tmp/bin/apptainer"
)

outside="$tmp/implicit-root-must-not-exist"
set +e
ESVIRITU_STAGING_ROOT="$outside" "$provision" "${common_args[@]}" >/dev/null 2>&1
missing_root_rc=$?
set -e
test "$missing_root_rc" -eq 2
test ! -e "$outside"

mismatch_root="$tmp/mismatch-root"
set +e
"$provision" --staging-root "$mismatch_root" "${common_args[@]}" \
  --database-sha256 "$(printf '%064d' 0)" >/dev/null 2>&1
mismatch_rc=$?
set -e
test "$mismatch_rc" -eq 20
test ! -e "$mismatch_root/db/v3.2.4"

incomplete_root="$tmp/incomplete-root"
set +e
"$provision" --staging-root "$incomplete_root" "${common_args[@]}" \
  --database-archive "$tmp/incomplete-database.tar.gz" \
  --database-sha256 "$(sha256_of "$tmp/incomplete-database.tar.gz")" >/dev/null 2>&1
incomplete_rc=$?
set -e
test "$incomplete_rc" -eq 20
test ! -e "$incomplete_root/db/v3.2.4"

missing_filter_root="$tmp/missing-filter-root"
set +e
"$provision" --staging-root "$missing_filter_root" "${common_args[@]}" \
  --phix-fasta-gz "$tmp/does-not-exist.fna.gz" >/dev/null 2>&1
missing_filter_rc=$?
set -e
test "$missing_filter_rc" -eq 20
test ! -e "$missing_filter_root/filter/filter_seqs.fna"

staging="$tmp/staging"
"$provision" --staging-root "$staging" "${common_args[@]}"
test -s "$staging/container/esviritu-1.3.4.sif"
test -s "$staging/container/esviritu-1.3.4.sif.sha256"
(cd "$staging/container" && sha256sum -c esviritu-1.3.4.sif.sha256)
test -s "$staging/db/v3.2.4/virus_pathogen_database.fna"
test -s "$staging/db/v3.2.4/virus_pathogen_database.all_metadata.tsv"
test -s "$staging/db/v3.2.4/virus_pathogen_database.mmi"
(cd "$staging/db/v3.2.4" && sha256sum -c asset.sha256)
grep -q '^>human$' "$staging/filter/filter_seqs.fna"
grep -q '^>phix$' "$staging/filter/filter_seqs.fna"
(cd "$staging/filter" && sha256sum -c filter_seqs.fna.sha256)
test -s "$staging/provenance/assets.json"
grep -q '"version": "1.3.4"' "$staging/provenance/assets.json"
grep -q 'exec .* prefetch --version' "$FAKE_APPTAINER_LOG"
grep -q 'exec .* fasterq-dump --version' "$FAKE_APPTAINER_LOG"
grep -q 'exec .* test -s /etc/ssl/certs/ca-certificates.crt' "$FAKE_APPTAINER_LOG"
grep -q 'sratoolkit\.3\.4\.1-ubuntu64\.tar\.gz' "$experiment_dir/container/EsViritu.def"
grep -q 'ec6e9056a2bfebcf23c6cd6e02951ef2' "$experiment_dir/container/EsViritu.def"
grep -q 'https://curl\.se/ca/cacert\.pem' "$experiment_dir/container/EsViritu.def"
grep -q '796f1389bfea13c0ed78f663b765baaff54a508e5483786bd6ece73c5e3e3cbe' "$experiment_dir/container/EsViritu.def"
test -z "$(find "$staging" \( -name '*.partial' -o -name '.provision.*' \) -print -quit)"

find "$staging" -type f -print0 | sort -z | xargs -0 sha256sum >"$tmp/before.sha256"
"$provision" --staging-root "$staging" "${common_args[@]}"
find "$staging" -type f -print0 | sort -z | xargs -0 sha256sum >"$tmp/after.sha256"
diff -u "$tmp/before.sha256" "$tmp/after.sha256"

echo "EsViritu asset provisioning tests passed"
