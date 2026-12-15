#!/usr/bin/env bash
set -euo pipefail

experiment_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
worker="$experiment_dir/worker/map_sra_run.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fakebin="$tmp/bin"
mkdir -p "$fakebin" "$tmp/staging" "$tmp/scratch"
log="$tmp/calls.log"
export FAKE_CALL_LOG="$log"

cat >"$fakebin/prefetch" <<'EOF'
#!/usr/bin/env bash
echo "prefetch $*" >>"$FAKE_CALL_LOG"
out=""; run=""
while (($#)); do case "$1" in --output-directory) out=$2; shift 2;; *) run=$1; shift;; esac; done
mkdir -p "$out/$run"; : >"$out/$run/$run.sra"
EOF
cat >"$fakebin/fasterq-dump" <<'EOF'
#!/usr/bin/env bash
echo "fasterq-dump $*" >>"$FAKE_CALL_LOG"
out=""; input=""; while (($#)); do case "$1" in -O) out=$2; shift 2;; -e|--size-check) shift 2;; --split-3) shift;; *) input=$1; shift;; esac; done
run=$(basename "$input"); run=${run%.sra}
echo "fasterq-parsed out=$out input=$input run=$run" >>"$FAKE_CALL_LOG"
if [[ ${FAKE_SINGLE:-0} == 1 ]]; then
  printf '@single\nACGT\n+\nIIII\n' >"$out/${run}.fastq"
  exit 0
fi
printf '@pair/1\nACGT\n+\nIIII\n' >"$out/${run}_1.fastq"
[[ ${FAKE_MISSING_MATE:-0} == 1 ]] && exit 0
printf '@pair/2\nACGT\n+\nIIII\n' >"$out/${run}_2.fastq"
printf '@orphan\nACGT\n+\nIIII\n' >"$out/${run}.fastq"
EOF
cat >"$fakebin/minimap2" <<'EOF'
#!/usr/bin/env bash
if [[ ${1:-} == --version ]]; then echo 2.30; exit; fi
echo "minimap2 $*" >>"$FAKE_CALL_LOG"
if [[ ${FAKE_ZERO:-0} == 1 ]]; then printf '@HD\tVN:1.6\n@SQ\tSN:ref\tLN:100\n'; exit; fi
printf '@HD\tVN:1.6\n@SQ\tSN:ref\tLN:100\nread\t0\tref\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n'
EOF
cat >"$fakebin/samtools" <<'EOF'
#!/usr/bin/env bash
echo "samtools $*" >>"$FAKE_CALL_LOG"
case "$1" in
  --version) echo 'samtools 1.22';;
  view)
    shift
    if [[ " $* " == *" -h "* ]]; then
      cat "${@: -1}"
    else
      out=""; while (($#)); do case "$1" in -o) out=$2; shift 2;; -@) shift 2;; *) shift;; esac; done
      cat >"$out"
    fi;;
  merge)
    shift; [[ $1 == -f ]] && shift; out=$1; shift; cat "$@" >"$out";;
  sort)
    shift; out=""; while (($#)); do case "$1" in -o) out=$2; shift 2;; -*) shift 2;; *) input=$1; shift;; esac; done
    cp "$input" "$out";;
  index) printf 'index\n' >"$2.bai";;
  idxstats) [[ $(cat "$2.bai") == index ]] && printf 'ref\t100\t1\t0\n';;
  quickcheck) test -f "${@: -1}";;
  *) exit 2;;
esac
EOF
cat >"$fakebin/sha256sum" <<'EOF'
#!/usr/bin/env bash
exec /usr/bin/sha256sum "$@"
EOF
chmod +x "$fakebin"/*
printf '>ref\nACGT\n' >"$tmp/reference.fasta"

PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000001 --layout PE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch" --expected-bytes 1234 \
  --memory-mb 4096 --disk-kib 20971520

grep -q -- 'minimap2 -ax sr --secondary=yes -N 5 -p 0' "$log"
grep -q -- 'fasterq-dump --split-3 --size-check off' "$log"
grep -q -- '-R @RG\\tID:SRR000001\\tSM:SRR000001' "$log"
grep -q -- 'samtools view -b -F 4' "$log"
test -s "$tmp/staging/SRR000001.mapped.bam"
test -f "$tmp/staging/SRR000001.mapped.bam.bai"
test -s "$tmp/staging/SRR000001.mapped.bam.sha256"
test -s "$tmp/staging/SRR000001.metrics.tsv"
grep -q '"status": "success"' "$tmp/staging/SRR000001.status.json"
grep -q '"bam_sha256": "[0-9a-f]\{64\}"' "$tmp/staging/SRR000001.status.json"
grep -q '"expected_bytes": 1234' "$tmp/staging/SRR000001.status.json"
grep -q '"memory_mb": 4096' "$tmp/staging/SRR000001.status.json"
grep -q '"disk_kib": 20971520' "$tmp/staging/SRR000001.status.json"
grep -q '"observed_layout": "PE_with_orphans"' "$tmp/staging/SRR000001.status.json"
grep -q '"retryable": false' "$tmp/staging/SRR000001.status.json"
grep -q '"started_at":' "$tmp/staging/SRR000001.status.json"
grep -q '"finished_at":' "$tmp/staging/SRR000001.status.json"
test -z "$(find "$tmp/scratch" -mindepth 1 -print -quit)"

before=$(grep -c '^prefetch ' "$log")
PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000001 --layout PE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
test "$(grep -c '^prefetch ' "$log")" -eq "$before"

printf '>changed\nACGT\n' >"$tmp/reference.fasta"
PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000001 --layout PE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
test "$(grep -c '^prefetch ' "$log")" -eq "$((before + 1))"

printf 'corrupt\n' >"$tmp/staging/SRR000001.mapped.bam.bai"
PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000001 --layout PE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
test "$(grep -c '^prefetch ' "$log")" -eq "$((before + 2))"

printf 'bad metrics\n' >"$tmp/staging/SRR000001.metrics.tsv"
PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000001 --layout PE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
test "$(grep -c '^prefetch ' "$log")" -eq "$((before + 3))"

printf 'stale' >"$tmp/staging/SRR000002.mapped.bam"
PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000002 --layout PE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
! grep -q stale "$tmp/staging/SRR000002.mapped.bam"
test -z "$(find "$tmp/staging" -name '*.tmp.*' -print -quit)"

FAKE_ZERO=1 FAKE_SINGLE=1 PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000004 --layout SE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
grep -q $'SRR000004\t0\t0' "$tmp/staging/SRR000004.metrics.tsv"
grep -q '"status": "success"' "$tmp/staging/SRR000004.status.json"

FAKE_MISSING_MATE=1 PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000005 --layout PE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
grep -q '"status": "success"' "$tmp/staging/SRR000005.status.json"
grep -q '"declared_layout": "PE"' "$tmp/staging/SRR000005.status.json"
grep -q '"observed_layout": "SE_from_mate1"' "$tmp/staging/SRR000005.status.json"
grep -q 'SRR000005_1.fastq' "$log"

PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000006 --layout SE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
grep -q '"status": "success"' "$tmp/staging/SRR000006.status.json"
grep -q '"declared_layout": "SE"' "$tmp/staging/SRR000006.status.json"
grep -q '"observed_layout": "PE_with_orphans"' "$tmp/staging/SRR000006.status.json"

export FAKE_FAIL_FASTERQ=1
cat >"$fakebin/fasterq-dump" <<'EOF'
#!/usr/bin/env bash
echo "fasterq-dump $*" >>"$FAKE_CALL_LOG"
exit 19
EOF
chmod +x "$fakebin/fasterq-dump"
set +e
PATH="$fakebin:$PATH" PYTHONPATH="$experiment_dir/src" "$worker" \
  --run SRR000003 --layout SE --preset sr --reference "$tmp/reference.fasta" \
  --staging-root "$tmp/staging" --scratch-root "$tmp/scratch"
failure_rc=$?
set -e
test "$failure_rc" -eq 10
grep -q '"status": "failed"' "$tmp/staging/SRR000003.status.json"
grep -q '"error_category": "input_materialization_failure"' "$tmp/staging/SRR000003.status.json"
grep -q '"retryable": true' "$tmp/staging/SRR000003.status.json"
test -z "$(find "$tmp/scratch" -mindepth 1 -print -quit)"

echo "worker lifecycle tests passed"
