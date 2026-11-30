#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
script="$root/scripts/deposit_labkey_32783.sh"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT

repo="$tmp/repository"
staging="$tmp/staging"
mkdir -p "$repo/docs" "$staging/results"
printf 'documentation\n' > "$repo/docs/index.md"
printf 'archive\n' > "$staging/results/sample.tar.gz"

row() {
    local root_name=$1 rel=$2 remote=$3 source sha bytes
    case "$root_name" in
        repository) source="$repo/$rel" ;;
        staging) source="$staging/$rel" ;;
        *) return 2 ;;
    esac
    sha=$(sha256sum "$source"); sha=${sha%% *}
    bytes=$(stat -c %s "$source")
    printf '%s\t%s\t%s\t%s\t%s\n' "$sha" "$bytes" "$root_name" "$rel" "$remote"
}

valid="$tmp/valid.tsv"
printf 'sha256\tbytes\tsource_root\tsource_path\tremote_path\n' > "$valid"
row repository docs/index.md 32783.md >> "$valid"
row staging results/sample.tar.gz artifacts/sample.tar.gz >> "$valid"

EXPERIMENT_ROOT="$repo" STAGING_ROOT="$staging" \
    "$script" --manifest "$valid" --resume --validate-only > "$tmp/valid.out"
grep -q 'validated 2 entries' "$tmp/valid.out"
grep -q 'verified existing' "$script"

duplicate="$tmp/duplicate.tsv"
cp "$valid" "$duplicate"
row repository docs/index.md artifacts/sample.tar.gz >> "$duplicate"
if EXPERIMENT_ROOT="$repo" STAGING_ROOT="$staging" \
    "$script" --manifest "$duplicate" --validate-only > "$tmp/duplicate.out" 2>&1; then
    echo 'duplicate remote destination was accepted' >&2
    exit 1
fi
grep -q 'duplicate remote path' "$tmp/duplicate.out"

escape="$tmp/escape.tsv"
printf 'sha256\tbytes\tsource_root\tsource_path\tremote_path\n' > "$escape"
printf '%064d\t1\trepository\t../outside\toutside\n' 0 >> "$escape"
if EXPERIMENT_ROOT="$repo" STAGING_ROOT="$staging" \
    "$script" --manifest "$escape" --validate-only > "$tmp/escape.out" 2>&1; then
    echo 'escaping source path was accepted' >&2
    exit 1
fi
grep -q 'unsafe source path' "$tmp/escape.out"

symlink="$tmp/symlink.tsv"
ln -s "$staging/results/sample.tar.gz" "$repo/docs/link.tar.gz"
printf 'sha256\tbytes\tsource_root\tsource_path\tremote_path\n' > "$symlink"
sha=$(sha256sum "$staging/results/sample.tar.gz"); sha=${sha%% *}
printf '%s\t8\trepository\tdocs/link.tar.gz\tlink.tar.gz\n' "$sha" >> "$symlink"
if EXPERIMENT_ROOT="$repo" STAGING_ROOT="$staging" \
    "$script" --manifest "$symlink" --validate-only > "$tmp/symlink.out" 2>&1; then
    echo 'symlinked source was accepted' >&2
    exit 1
fi
grep -q 'symlink' "$tmp/symlink.out"

secret="$tmp/secret.tsv"
printf 'secret\n' > "$repo/.env"
printf 'sha256\tbytes\tsource_root\tsource_path\tremote_path\n' > "$secret"
sha=$(sha256sum "$repo/.env"); sha=${sha%% *}
printf '%s\t7\trepository\t.env\t.env\n' "$sha" >> "$secret"
if EXPERIMENT_ROOT="$repo" STAGING_ROOT="$staging" \
    "$script" --manifest "$secret" --validate-only > "$tmp/secret.out" 2>&1; then
    echo 'secret-bearing filename was accepted' >&2
    exit 1
fi
grep -q 'secret-bearing' "$tmp/secret.out"

mismatch="$tmp/mismatch.tsv"
cp "$valid" "$mismatch"
sed -i '2s/^[0-9a-f]\{64\}/0000000000000000000000000000000000000000000000000000000000000000/' "$mismatch"
if EXPERIMENT_ROOT="$repo" STAGING_ROOT="$staging" \
    "$script" --manifest "$mismatch" --validate-only > "$tmp/mismatch.out" 2>&1; then
    echo 'checksum mismatch was accepted' >&2
    exit 1
fi
grep -q 'checksum mismatch' "$tmp/mismatch.out"

blocked_suffix="$tmp/blocked-suffix.tsv"
printf 'sha256\tbytes\tsource_root\tsource_path\tremote_path\n' > "$blocked_suffix"
row repository docs/index.md scripts/example.sh >> "$blocked_suffix"
if EXPERIMENT_ROOT="$repo" STAGING_ROOT="$staging" \
    "$script" --manifest "$blocked_suffix" --validate-only > "$tmp/blocked-suffix.out" 2>&1; then
    echo 'LabKey-blocked remote suffix was accepted' >&2
    exit 1
fi
grep -q 'LabKey-blocked remote suffix' "$tmp/blocked-suffix.out"

echo 'LabKey deposit manifest tests passed'
