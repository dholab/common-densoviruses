#!/usr/bin/env bash
set -euo pipefail
: "${_CONDOR_SCRATCH_DIR:?execute-local scratch is required}"
cd "$_CONDOR_SCRATCH_DIR/payload"
sha256sum --strict --check payload.sha256
exec python3 strong_signal_archive.py recover --manifest producer-manifest.tsv --lock reference-lock.json \
  --run "$1" --fingerprint 39af7d1023ecc3659b1e976f3b12bf882831012763c0a0f31305bf43a32ad4b7 --producer-worker producer-worker.py \
  --transaction /staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs/.SRR22753756.txn.32de8cd6bee7451c94a7bc1838478e3f --assets /staging/groups/oconnor_group/32783/strong-densovirus-follow-up/assets --staging-root /staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs
