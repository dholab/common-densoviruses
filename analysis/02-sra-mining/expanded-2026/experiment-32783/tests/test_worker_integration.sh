#!/usr/bin/env bash
set -euo pipefail

experiment_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
worker="$experiment_dir/worker/map_sra_run.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/bin" "$tmp/staging" "$tmp/scratch"

sequence=ACGTTGCATGTCAGTACGATCGTACCTGAGCTAGTCGATGCTAGGCTAACGTTCGATCGGATCCGATGACCTAGTCGACGTTAGCATCGATGCTAGCTACGATCGTGACTGATCGTAGCTAGCATGCTAGTCGATCGATGGCATCGTAGCATGACGATCGTACGATGCTAGTCAGCTAGCATCGATCGTACGATGCTAGCATGATCGTAGCTAGCATGCTAGTCGATCGATGC
read=${sequence:40:120}
printf '>ref_a\n%s\n>ref_b\n%s\n' "$sequence" "$sequence" >"$tmp/reference.fasta"

cat >"$tmp/bin/prefetch" <<'EOF'
#!/usr/bin/env bash
out=""; run=""
while (($#)); do case "$1" in --output-directory) out=$2; shift 2;; --max-size) shift 2;; *) run=$1; shift;; esac; done
mkdir -p "$out/$run"; : >"$out/$run/$run.sra"
EOF
cat >"$tmp/bin/fasterq-dump" <<'EOF'
#!/usr/bin/env bash
out=""; while (($#)); do case "$1" in -O) out=$2; shift 2;; *) input=$1; shift;; esac; done
run=$(basename "$input"); run=${run%.sra}
printf '@shared\n%s\n+\n%s\n' "$SYNTHETIC_READ" "$(printf '%*s' "${#SYNTHETIC_READ}" '' | tr ' ' I)" >"$out/$run.fastq"
EOF
chmod +x "$tmp/bin/prefetch" "$tmp/bin/fasterq-dump"

SYNTHETIC_READ=$read PATH="$tmp/bin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR99999999 --layout SE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"

samtools quickcheck "$tmp/staging/SRR99999999.mapped.bam"
samtools view -H "$tmp/staging/SRR99999999.mapped.bam" | grep -q $'@RG\tID:SRR99999999\tSM:SRR99999999'
test -f "$tmp/staging/SRR99999999.mapped.bam.bai"
(cd "$tmp/staging" && sha256sum -c SRR99999999.mapped.bam.sha256)
reference_count=$(samtools view "$tmp/staging/SRR99999999.mapped.bam" | awk '$1 == "shared" {seen[$3]=1} END {print length(seen)}')
test "$reference_count" -ge 2
awk -F '\t' 'NR == 2 {exit !($2 == 1 && $8 == 1 && $9 == "ref_a:1;ref_b:1")}' \
  "$tmp/staging/SRR99999999.metrics.tsv"
grep -q '"status": "success"' "$tmp/staging/SRR99999999.status.json"
test -z "$(find "$tmp/scratch" -mindepth 1 -print -quit)"

echo "real minimap2/samtools integration test passed"
