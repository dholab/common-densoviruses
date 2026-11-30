#!/usr/bin/env bash
set -euo pipefail
: "${_CONDOR_SCRATCH_DIR:?execute-local scratch is required}"
cd "$_CONDOR_SCRATCH_DIR/payload"
sha256sum --strict --check payload.sha256
exec python3 strong_signal_archive.py run --manifest manifest.tsv --lock reference-lock.json \
  --run "$1" --assets /staging/groups/oconnor_group/32783/strong-densovirus-follow-up/assets \
  --staging-root /staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs --scratch-root "$_CONDOR_SCRATCH_DIR"
