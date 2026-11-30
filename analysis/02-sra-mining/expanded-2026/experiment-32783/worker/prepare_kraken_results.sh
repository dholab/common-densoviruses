#!/usr/bin/env bash
set -euo pipefail

results_root=${1:?results root required}
case "$results_root" in
  /staging/groups/oconnor_group/32783/kraken/* | \
  /staging/groups/oconnor_group/32783/kraken-core-nt/*) ;;
  *) echo "refusing unexpected results root: $results_root" >&2; exit 2;;
esac

if [[ $results_root == /staging/groups/oconnor_group/32783/kraken-core-nt/production/kraken-2.1.5-577463de ]]; then
  mkdir -p "$results_root/results" "$results_root/ledgers" "$results_root/partials"
  test -d "$results_root/results" -a -d "$results_root/ledgers" -a -d "$results_root/partials"
else
  mkdir -p "$results_root"
  test -d "$results_root"
fi
