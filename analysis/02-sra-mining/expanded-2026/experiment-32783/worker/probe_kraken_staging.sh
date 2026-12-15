#!/usr/bin/env bash
set -euo pipefail

root=${1:?production root required}
case "$root" in
  /staging/groups/oconnor_group/32783/kraken-core-nt/production/kraken-2.1.5-577463de) ;;
  *) echo "refusing unexpected production root" >&2; exit 2;;
esac
for child in results ledgers partials; do test -d "$root/$child"; done
lock="$root/partials/.flock-probe.lock"
cleanup() { rm -f "$lock"; }
trap cleanup EXIT
exec {probe_fd}>"$lock"
flock -n "$probe_fd"
if flock -n "$lock" -c true; then echo "concurrent flock unexpectedly succeeded" >&2; exit 1; fi
flock -u "$probe_fd"
flock -n "$lock" -c true
df -Pk "$root"
printf 'staging-flock-probe=pass\n'
