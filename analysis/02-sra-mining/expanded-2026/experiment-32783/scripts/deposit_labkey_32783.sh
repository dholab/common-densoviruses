#!/usr/bin/env bash
# Validate and deposit experiment 32783 artifacts to LabKey WebDAV.
# Credentials are read without export and are never placed on a command line.
set +x
set -euo pipefail

experiment_root=${EXPERIMENT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
staging_root=${STAGING_ROOT:-/staging/groups/oconnor_group/32783}
labkey_host=${LABKEY_HOST:-https://dholk.primate.wisc.edu}
labkey_base=${LABKEY_WEBDAV_URL:-${labkey_host}/_webdav/dho/experiments/32783/%40files/}
credential_file=${LABKEY_ENV_FILE:-/home/dhoconno/dho_experiments/experiments/2026/32516/.env}
expected_emails=${LABKEY_EXPECTED_EMAILS:-doconnor@primate.wisc.edu}
verification_log=${LABKEY_VERIFICATION_LOG:-$experiment_root/labkey-deposit.verified.tsv}

manifest=
validate_only=0
resume=0
while (($#)); do
    case "$1" in
        --manifest) manifest=${2:?}; shift 2 ;;
        --validate-only) validate_only=1; shift ;;
        --resume) resume=1; shift ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done
[[ -n "$manifest" && -f "$manifest" ]] || { echo 'need --manifest FILE' >&2; exit 2; }

experiment_root=$(realpath -e -- "$experiment_root")
staging_root=$(realpath -e -- "$staging_root")

declare -a sources=() remotes=() hashes=() sizes=()
declare -A seen_remote=()
deny_names='^(\.env.*|\.netrc|id_rsa|id_ed25519|.*\.(pem|p12|jks))$'
deny_remote_suffixes='\.(ini|sh)$'

safe_relative() {
    local value=$1 label=$2 segment
    [[ -n "$value" && "$value" != /* && "$value" != *$'\t'* && "$value" != *$'\n'* ]] || {
        echo "unsafe $label: $value" >&2; return 1;
    }
    IFS='/' read -r -a parts <<< "$value"
    for segment in "${parts[@]}"; do
        [[ -n "$segment" && "$segment" != . && "$segment" != .. ]] || {
            echo "unsafe $label: $value" >&2; return 1;
        }
    done
}

header=
IFS= read -r header < "$manifest" || true
[[ "$header" == $'sha256\tbytes\tsource_root\tsource_path\tremote_path' ]] || {
    echo 'invalid manifest header' >&2; exit 1;
}

line_number=1
while IFS=$'\t' read -r expected_sha expected_bytes root_name source_path remote_path extra ||
      [[ -n "${expected_sha}${expected_bytes}${root_name}${source_path}${remote_path}${extra}" ]]; do
    line_number=$((line_number + 1))
    [[ -z "${extra:-}" ]] || { echo "too many fields at line $line_number" >&2; exit 1; }
    [[ "$expected_sha" =~ ^[0-9a-f]{64}$ ]] || { echo "invalid sha256 at line $line_number" >&2; exit 1; }
    [[ "$expected_bytes" =~ ^[0-9]+$ ]] || { echo "invalid byte count at line $line_number" >&2; exit 1; }
    safe_relative "$source_path" 'source path' || exit 1
    safe_relative "$remote_path" 'remote path' || exit 1
    [[ ! "$remote_path" =~ $deny_remote_suffixes ]] || {
        echo "LabKey-blocked remote suffix: $remote_path" >&2; exit 1;
    }
    [[ -z ${seen_remote["$remote_path"]+x} ]] || { echo "duplicate remote path: $remote_path" >&2; exit 1; }
    seen_remote["$remote_path"]=1

    case "$root_name" in
        repository) source_root=$experiment_root ;;
        staging) source_root=$staging_root ;;
        *) echo "unknown source root at line $line_number: $root_name" >&2; exit 1 ;;
    esac
    source=$source_root/$source_path
    [[ -f "$source" && ! -L "$source" ]] || { echo "missing, non-regular, or symlink source: $source_path" >&2; exit 1; }
    lexical=$(realpath -se -- "$source")
    canonical=$(realpath -e -- "$source")
    [[ "$lexical" == "$canonical" && "$canonical" == "$source_root/"* ]] || {
        echo "source escapes root or traverses a symlink: $source_path" >&2; exit 1;
    }
    basename=${source_path##*/}
    [[ ! "$basename" =~ $deny_names ]] || { echo "secret-bearing filename: $source_path" >&2; exit 1; }

    actual_bytes=$(stat -c %s -- "$canonical")
    [[ "$actual_bytes" == "$expected_bytes" ]] || { echo "size mismatch: $source_path" >&2; exit 1; }
    actual_sha=$(sha256sum -- "$canonical"); actual_sha=${actual_sha%% *}
    [[ "$actual_sha" == "$expected_sha" ]] || { echo "checksum mismatch: $source_path" >&2; exit 1; }

    sources+=("$canonical")
    remotes+=("$remote_path")
    hashes+=("$expected_sha")
    sizes+=("$expected_bytes")
done < <(tail -n +2 "$manifest")

[[ ${#sources[@]} -gt 0 ]] || { echo 'manifest contains no entries' >&2; exit 1; }
total_bytes=0
for size in "${sizes[@]}"; do total_bytes=$((total_bytes + size)); done
echo "validated ${#sources[@]} entries ($total_bytes bytes)"
((validate_only == 0)) || exit 0

[[ -f "$credential_file" ]] || { echo 'LabKey credential file is unavailable' >&2; exit 1; }
LABKEY_APIKEY=$(sed -n 's/^[[:space:]]*\(export[[:space:]]\+\)\{0,1\}LABKEY_APIKEY=//p' "$credential_file" | tail -1)
LABKEY_APIKEY=${LABKEY_APIKEY%\"}; LABKEY_APIKEY=${LABKEY_APIKEY#\"}
LABKEY_APIKEY=${LABKEY_APIKEY%\'}; LABKEY_APIKEY=${LABKEY_APIKEY#\'}
[[ -n "$LABKEY_APIKEY" ]] || { echo 'LabKey API key is empty' >&2; exit 1; }

curl_config() {
    local credential="apikey:$LABKEY_APIKEY"
    [[ "$credential" != *$'\n'* && "$credential" != *$'\r'* ]] || return 1
    credential=${credential//\\/\\\\}; credential=${credential//\"/\\\"}
    printf 'user = "%s"\n' "$credential"
}
api() { curl --silent --show-error --fail-with-body --config <(curl_config) --max-time 7200 "$@"; }
api_status() { curl --silent --show-error --config <(curl_config) --max-time 7200 --output /dev/null --write-out '%{http_code}' "$@"; }

api "${labkey_host}/login-whoAmI.api" | EXPECTED_EMAILS="$expected_emails" python3 -c '
import json, os, sys
d = json.load(sys.stdin)
email = d.get("email")
allowed = {x.casefold() for x in os.environ["EXPECTED_EMAILS"].split()}
if d.get("success") is not True or not email or email.casefold() not in allowed:
    raise SystemExit("LabKey authenticated identity is not approved")
print(f"authenticated as {email}")
'

code=$(api_status -X PROPFIND -H 'Depth: 0' "$labkey_base")
case "$code" in
    200|207) ;;
    *) echo "LabKey destination preflight failed: HTTP $code" >&2; exit 1 ;;
esac

urlencode_path() {
    python3 -c 'import sys; from urllib.parse import quote; print("/".join(quote(x, safe="") for x in sys.argv[1].split("/")))' "$1"
}
remote_url() { printf '%s%s' "${labkey_base%/}/" "$(urlencode_path "$1")"; }

declare -A made_collections=()
ensure_collections() {
    local remote=$1 parent part path= url code verify
    parent=${remote%/*}
    [[ "$parent" != "$remote" ]] || return 0
    IFS='/' read -r -a parts <<< "$parent"
    for part in "${parts[@]}"; do
        path=${path:+$path/}$part
        [[ -z ${made_collections["$path"]+x} ]] || continue
        url="${labkey_base%/}/$(urlencode_path "$path")/"
        code=$(api_status -X MKCOL "$url")
        case "$code" in
            201) ;;
            405)
                verify=$(api_status -X PROPFIND -H 'Depth: 0' "$url")
                [[ "$verify" == 200 || "$verify" == 207 ]] || { echo "collection unavailable: $path" >&2; return 1; }
                ;;
            *) echo "collection creation failed for $path: HTTP $code" >&2; return 1 ;;
        esac
        made_collections["$path"]=1
    done
}

verification_tmp=$(mktemp --tmpdir="$experiment_root" .labkey-deposit.verified.tmp.XXXXXXXX)
trap 'rm -f -- "$verification_tmp"' EXIT
printf 'sha256\tbytes\tremote_path\n' > "$verification_tmp"
for i in "${!sources[@]}"; do
    source=${sources[$i]}; remote=${remotes[$i]}; expected_sha=${hashes[$i]}; expected_bytes=${sizes[$i]}
    ensure_collections "$remote"
    if ((resume)); then
        # A prior attempt may have uploaded and verified this object before a
        # later filename or network failure. Reuse it only after streaming the
        # complete remote object through the expected SHA-256 check.
        if actual_sha=$(api "$(remote_url "$remote")" 2>/dev/null | sha256sum); then
            actual_sha=${actual_sha%% *}
            if [[ "$actual_sha" == "$expected_sha" ]]; then
                printf '%s\t%s\t%s\n' "$expected_sha" "$expected_bytes" "$remote" >> "$verification_tmp"
                echo "verified existing $remote"
                continue
            fi
        fi
    fi
    code=$(api_status -T "$source" "$(remote_url "$remote")")
    case "$code" in 200|201|204) ;; *) echo "upload failed for $remote: HTTP $code" >&2; exit 1 ;; esac
    actual_sha=$(api "$(remote_url "$remote")" | sha256sum); actual_sha=${actual_sha%% *}
    [[ "$actual_sha" == "$expected_sha" ]] || { echo "remote checksum mismatch: $remote" >&2; exit 1; }
    printf '%s\t%s\t%s\n' "$expected_sha" "$expected_bytes" "$remote" >> "$verification_tmp"
    echo "verified $remote"
done
chmod 0644 "$verification_tmp"
mv -T -- "$verification_tmp" "$verification_log"
trap - EXIT
echo "LabKey deposit complete: ${#sources[@]} entries"
