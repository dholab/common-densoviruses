#!/usr/bin/env bash
set -euo pipefail

experiment_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
worker="$experiment_dir/worker/run_esviritu_project.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fakebin="$tmp/bin"
mkdir -p "$fakebin" "$tmp/db" "$tmp/filter"
call_log="$tmp/calls.log"
export FAKE_CALL_LOG="$call_log"
export REAL_SAMTOOLS
REAL_SAMTOOLS=$(command -v samtools)

printf '>ACC1.1\nCAACCGGTTG\n' >"$tmp/db/virus_pathogen_database.fna"
"$REAL_SAMTOOLS" faidx "$tmp/db/virus_pathogen_database.fna"
printf 'Accession\tAssembly\nACC1.1\tASM1\n' >"$tmp/db/virus_pathogen_database.all_metadata.tsv"
db_digest=$(sha256sum "$tmp/db/virus_pathogen_database.fna" | cut -d ' ' -f 1)
(cd "$tmp/db" && printf '%s  %s\n' "$db_digest" virus_pathogen_database.fna >asset.sha256)
printf '>human\nACGT\n' >"$tmp/filter/filter_seqs.fna"
filter_digest=$(sha256sum "$tmp/filter/filter_seqs.fna" | cut -d ' ' -f 1)
(cd "$tmp/filter" && printf '%s  %s\n' "$filter_digest" filter_seqs.fna >filter_seqs.fna.sha256)

cat >"$tmp/template.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:ACC1.1	LN:10
read	0	ACC1.1	1	60	10M	*	0	0	TAACCGGTTG	IIIIIIIIII
EOF
"$REAL_SAMTOOLS" view -b -o "$tmp/template.bam" "$tmp/template.sam"
"$REAL_SAMTOOLS" index "$tmp/template.bam"
export FAKE_BAM="$tmp/template.bam"

cat >"$fakebin/prefetch" <<'EOF'
#!/usr/bin/env bash
echo "prefetch $*" >>"$FAKE_CALL_LOG"
out=""; run=""
while (($#)); do case "$1" in --output-directory) out=$2; shift 2;; --max-size) shift 2;; *) run=$1; shift;; esac; done
mkdir -p "$out/$run"; printf 'sra\n' >"$out/$run/$run.sra"
EOF

cat >"$fakebin/fasterq-dump" <<'EOF'
#!/usr/bin/env bash
echo "fasterq-dump $*" >>"$FAKE_CALL_LOG"
out=""; input=""
while (($#)); do case "$1" in -O) out=$2; shift 2;; -e) shift 2;; --split-3) shift;; *) input=$1; shift;; esac; done
run=$(basename "$input"); run=${run%.sra}
write_read() { printf '@%s\n%s\n+\n%s\n' "$1" "$2" "$(printf '%*s' "${#2}" '' | tr ' ' I)"; }
if [[ ${FAKE_LAYOUT:-SE} == PE_ORPHAN ]]; then
  write_read pair/1 AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA >"$out/${run}_1.fastq"
  write_read pair/2 AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA >"$out/${run}_2.fastq"
  write_read orphan AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA >"$out/${run}.fastq"
else
  { write_read short AAAAAAAAAAAAAAAAAAAA; write_read median AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA; write_read long AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA; } >"$out/$run.fastq"
fi
EOF

cat >"$fakebin/EsViritu" <<'EOF'
#!/usr/bin/env bash
if [[ ${1:-} == --version ]]; then echo 1.3.4; exit 0; fi
echo "EsViritu $*" >>"$FAKE_CALL_LOG"
workdir=""; output=""; sample=""; filter=False
while (($#)); do
  case "$1" in
    -wd) workdir=$2; shift 2;; -o) output=$2; shift 2;; -s) sample=$2; shift 2;;
    -f) filter=$2; shift 2;; *) shift;;
  esac
done
pass=sensitivity; [[ $filter == True ]] && pass=host_filtered
if [[ ${FAKE_NO_HIT_PASS:-} == "$pass" ]]; then
  echo 'No reads aligned after initial mapping. Exiting...' >&2
  exit 1
fi
dest="$workdir/$output"
mkdir -p "$dest/${sample}_temp"
printf 'sample_ID\tAccession\tAssembly\tread_count\n%s\tACC1.1\tASM1\t1\n' "$sample" >"$dest/$sample.detected_virus.info.tsv"
printf '>consensus\nACGT\n' >"$dest/${sample}_final_consensus.fasta"
printf 'reads: 3\n' >"$dest/${sample}_esviritu.readstats.yaml"
cp "$FAKE_BAM" "$dest/${sample}_temp/$sample.third.filt.sorted.bam"
cp "$FAKE_BAM.bai" "$dest/${sample}_temp/$sample.third.filt.sorted.bam.bai"
EOF
chmod +x "$fakebin"/*

run_worker() {
  local staging=$1 layout=${2:-SE} reads=${3:-3}
  mkdir -p "$staging/scratch" "$staging/results"
  PATH="$fakebin:$PATH" "$worker" \
    --run ERR13760299 --layout "$layout" --original-spots "$reads" --original-reads "$reads" \
    --base-count 300 --passes sensitivity,host_filtered --database-dir "$tmp/db" \
    --filter-dir "$tmp/filter" --results-root "$staging/results" --staging-root "$staging" \
    --image-sha256 "$(printf 'a%.0s' {1..64})" --pangenome-sha256 "$db_digest" \
    --filter-sha256 "$filter_digest" --scratch-root "$staging/scratch" \
    --cpus 4 --memory-mb 8192 --disk-kib 31457280 --expected-bytes 100 \
    --fastq-ftp ftp.example/run.fastq.gz --tool-root "$experiment_dir"
}

staging="$tmp/staging"
run_worker "$staging"
test "$(grep -c '^prefetch ' "$call_log")" -eq 1
test "$(grep -c '^fasterq-dump ' "$call_log")" -eq 1
test "$(grep -c '^EsViritu ' "$call_log")" -eq 2
grep -q -- '--keep True' "$call_log"
grep -q -- '--dedup False' "$call_log"
grep -q -- '--min-align-length 45' "$call_log"
grep -q -- '-f False' "$call_log"
grep -q -- '-f True.*--filter_dir' "$call_log"

for pass in sensitivity host_filtered; do
  archive="$staging/results/ERR13760299.$pass.esviritu-lge.tar.gz"
  test -s "$archive"
  test -s "$archive.sha256"
  test -s "$staging/results/ERR13760299.$pass.status.json"
  PYTHONPATH="$experiment_dir/src" python "$experiment_dir/scripts/validate_esviritu_lge_archive.py" \
    --archive "$archive" --checksum "$archive.sha256" \
    --status "$staging/results/ERR13760299.$pass.status.json" >/dev/null
  tar -tzf "$archive" | grep -q "ERR13760299_${pass}_temp/ERR13760299_${pass}.third.filt.sorted.bam"
  ! tar -tzf "$archive" | grep -Eq '\.(fastq|sra)$'
done
test -s "$staging/results/ERR13760299.esviritu-project.status.json"
test -z "$(find "$staging/scratch" -mindepth 1 -print -quit)"

before_prefetch=$(grep -c '^prefetch ' "$call_log")
before_sensitivity=$(grep -c '^-\{0,1\}EsViritu .*ERR13760299_sensitivity' "$call_log" || true)
rm "$staging/results/ERR13760299.host_filtered.esviritu-lge.tar.gz" \
  "$staging/results/ERR13760299.host_filtered.esviritu-lge.tar.gz.sha256" \
  "$staging/results/ERR13760299.host_filtered.status.json" \
  "$staging/results/ERR13760299.esviritu-project.status.json"
run_worker "$staging"
test "$(grep -c '^prefetch ' "$call_log")" -eq "$((before_prefetch + 1))"
test "$(grep -c 'ERR13760299_sensitivity' "$call_log")" -eq "$before_sensitivity"

paired_staging="$tmp/staging-paired"
FAKE_LAYOUT=PE_ORPHAN run_worker "$paired_staging" PE 3
grep 'ERR13760299_sensitivity' "$call_log" | tail -n 1 | grep -q -- '-p unpaired'
test -z "$(find "$paired_staging/scratch" -mindepth 1 -print -quit)"

nohit_staging="$tmp/staging-nohit"
FAKE_NO_HIT_PASS=sensitivity run_worker "$nohit_staging"
grep -q '"state": "no_hits"' "$nohit_staging/results/ERR13760299.sensitivity.status.json"
PYTHONPATH="$experiment_dir/src" python "$experiment_dir/scripts/validate_esviritu_lge_archive.py" \
  --archive "$nohit_staging/results/ERR13760299.sensitivity.esviritu-lge.tar.gz" \
  --checksum "$nohit_staging/results/ERR13760299.sensitivity.esviritu-lge.tar.gz.sha256" \
  --status "$nohit_staging/results/ERR13760299.sensitivity.status.json" >/dev/null

echo 'Project EsViritu worker lifecycle tests passed'
