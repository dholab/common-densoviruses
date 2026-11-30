#!/usr/bin/env bash
set -euo pipefail

image=${KRAKEN_CORE_NT_SIF:?set KRAKEN_CORE_NT_SIF to the Kraken core-nt SIF}
run=${KRAKEN_CORE_NT_PROBE_RUN:-ERR13760299}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

test "$(apptainer exec --cleanenv "$image" kraken2 --version | head -n 1)" = "Kraken version 2.1.5"
classify_libraries=$(apptainer exec --cleanenv "$image" ldd /opt/kraken2-2.1.5/libexec/classify)
[[ $classify_libraries != *"not found"* ]]
test "$(apptainer exec --cleanenv "$image" bracken -v 2>&1 | head -n 1)" = "Bracken v3.0.1"
test "$(apptainer exec --cleanenv "$image" prefetch --version | awk 'NR == 1 {print $NF}')" = "3.4.1"
apptainer exec --cleanenv "$image" test -s /etc/ssl/certs/ca-certificates.crt

# Resolve a real accession without downloading it. A working TLS trust chain
# returns success after prefetch skips the object at this deliberately tiny cap.
apptainer exec --cleanenv "$image" \
  prefetch --max-size 1 --output-directory "$tmp/sra" "$run"
test ! -e "$tmp/sra/$run/$run.sra"

echo "Kraken core-nt container integration test passed"
