#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
supervisor="$root/worker/run_kraken_core_nt_shard.sh"
tmp=$(mktemp -d)
trap 'find "$tmp" -type f -delete; find "$tmp" -depth -type d -empty -delete' EXIT
fake="$tmp/tool"
mkdir -p "$fake/worker" "$fake/scripts" "$fake/src/densovirus_sra" "$tmp/db" "$tmp/results" "$tmp/ledgers" "$tmp/partials" "$tmp/scratch" "$tmp/bin"
cp "$root/scripts/update_kraken_core_nt_ledger.py" "$fake/scripts/"
cp "$root/src/densovirus_sra/"{__init__.py,config.py,kraken_core_nt_ledger.py,kraken_core_nt_method.py} "$fake/src/densovirus_sra/"

for name in hash.k2d opts.k2d taxo.k2d database75mers.kmer_distrib; do printf '%s\n' "$name" >"$tmp/db/$name"; done
truncate -s 67108864 "$tmp/db/hash.k2d"
DB="$tmp/db" LOCK="$tmp/lock.json" METHOD="$tmp/method.json" python - <<'PY'
import hashlib,json,os,pathlib
db=pathlib.Path(os.environ['DB'])
files={p.name:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in db.iterdir()}
lock=pathlib.Path(os.environ['LOCK']); lock.write_text(json.dumps({'database':'core-nt-20251015','files':files},sort_keys=True)+'\n')
p={'schema':'kraken-method-v1','database_id':'core-nt-20251015','container_sha256':'c'*64,'database_lock_sha256':hashlib.sha256(lock.read_bytes()).hexdigest(),'kraken_version':'Kraken version 2.1.5','bracken_package':'3.1--h9948957_0','bracken_version':'Bracken v3.0.1','kraken':{'confidence':0.2,'minimum_hit_groups':2},'bracken':{'read_length':75,'rank':'S','threshold':1}}
p['method_id']=hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()
pathlib.Path(os.environ['METHOD']).write_text(json.dumps(p,sort_keys=True)+'\n')
PY

cat >"$tmp/shard.tsv" <<'EOF'
ordinal	run_accession	original_reads	base_count	reported_fastq_bytes
1	ERR1	2	152	100
2	ERR2	2	152	100
3	ERR3	2	152	100
EOF
shard_sha=$(sha256sum "$tmp/shard.tsv" | cut -d ' ' -f 1)

cat >"$fake/scripts/validate_kraken_core_nt_archive.py" <<'PY'
#!/usr/bin/env python3
import argparse,json,pathlib,sys
p=argparse.ArgumentParser(); p.add_argument('--archive',type=pathlib.Path,required=True); p.add_argument('--checksum',type=pathlib.Path,required=True); p.add_argument('--status',type=pathlib.Path,required=True); p.add_argument('--expected-method-id',required=True); p.add_argument('--expected-database-lock-sha256',required=True); p.add_argument('--expected-container-sha256',required=True); a=p.parse_args()
try: s=json.loads(a.status.read_text())
except Exception: sys.exit(1)
if not a.archive.is_file() or not a.checksum.is_file() or s.get('state')!='complete' or s.get('method_id')!=a.expected_method_id: sys.exit(1)
print('valid')
PY

cat >"$fake/worker/run_kraken_core_nt_run.sh" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
run=""; results=""; attempt=""; method=""
while (($#)); do case "$1" in --run) run=$2; shift 2;; --results-root) results=$2; shift 2;; --attempt-result) attempt=$2; shift 2;; --method-file) method=$2; shift 2;; *) shift 2;; esac; done
echo "$run" >>"$FAKE_RUN_CALLS"
if [[ $run == ERR3 && ! -e $FAKE_FAIL_ONCE ]]; then
  touch "$FAKE_FAIL_ONCE"
  printf '{"exit_code":10,"last_stage":"prefetch"}\n' >"$attempt"
  exit 10
fi
archive="$run.core-nt-20251015.fake.tar.gz"; printf archive >"$results/$archive"; printf checksum >"$results/$archive.sha256"
METHOD="$method" STATUS="$results/$run.core-nt-20251015.kraken.status.json" ARCHIVE="$archive" RUN="$run" python - <<'PY'
import json,os,pathlib
m=json.load(open(os.environ['METHOD'])); pathlib.Path(os.environ['STATUS']).write_text(json.dumps({'state':'complete','archive':os.environ['ARCHIVE'],'run_accession':os.environ['RUN'],'method_id':m['method_id']})+'\n')
PY
printf '{"exit_code":0,"last_stage":"complete"}\n' >"$attempt"
SH

cat >"$tmp/bin/cp" <<'SH'
#!/usr/bin/env bash
echo copy >>"$FAKE_COPY_CALLS"
exec /usr/bin/cp "$@"
SH
chmod +x "$fake/scripts/validate_kraken_core_nt_archive.py" "$fake/worker/run_kraken_core_nt_run.sh" "$tmp/bin/cp"
export FAKE_RUN_CALLS="$tmp/run-calls" FAKE_COPY_CALLS="$tmp/copy-calls" FAKE_FAIL_ONCE="$tmp/fail-once"

METHOD="$tmp/method.json" RESULTS="$tmp/results" python - <<'PY'
import json,os,pathlib
m=json.load(open(os.environ['METHOD'])); r=pathlib.Path(os.environ['RESULTS']); run='ERR1'; archive=f'{run}.core-nt-20251015.fake.tar.gz'
(r/archive).write_text('archive'); (r/(archive+'.sha256')).write_text('checksum'); (r/f'{run}.core-nt-20251015.kraken.status.json').write_text(json.dumps({'state':'complete','archive':archive,'run_accession':run,'method_id':m['method_id']})+'\n')
PY

run_supervisor() {
  ( ulimit -v 65536
  PATH="$tmp/bin:$PATH" "$supervisor" --shard-id core-nt-001 --run-manifest "$tmp/shard.tsv" --run-manifest-sha256 "$shard_sha" \
    --method-file "$tmp/method.json" --db-source "$tmp/db" --database-lock-manifest "$tmp/lock.json" \
    --results-root "$tmp/results" --ledger-root "$tmp/ledgers" --partial-root "$tmp/partials" --scratch-root "$tmp/scratch" \
    --cpus 8 --stop-starting-after-seconds 79200 --scratch-margin-bytes 0 --tool-root "$fake" )
}

run_supervisor
test "$(cat "$tmp/run-calls")" = $'ERR2\nERR3'
test "$(wc -l <"$tmp/copy-calls")" -eq 1
python -c 'import json,sys; p=json.load(open(sys.argv[1])); assert p["state"]=="complete_with_unresolved" and p["runs"]["ERR2"]["state"]=="published"' "$tmp/ledgers/core-nt-001.json"
err2_sha=$(sha256sum "$tmp/results/ERR2.core-nt-20251015.kraken.status.json")

: >"$tmp/run-calls"; : >"$tmp/copy-calls"
run_supervisor
test "$(cat "$tmp/run-calls")" = ERR3
test "$(wc -l <"$tmp/copy-calls")" -eq 1
test "$(sha256sum "$tmp/results/ERR2.core-nt-20251015.kraken.status.json")" = "$err2_sha"
python -c 'import json,sys; assert json.load(open(sys.argv[1]))["state"]=="complete"' "$tmp/ledgers/core-nt-001.json"

printf 'corrupt\n' >"$tmp/ledgers/core-nt-001.json"; : >"$tmp/run-calls"; : >"$tmp/copy-calls"
run_supervisor
test ! -s "$tmp/run-calls"
test ! -s "$tmp/copy-calls"
python -c 'import json,sys; p=json.load(open(sys.argv[1])); assert p["state"]=="complete" and p["totals"]["skipped"]==3' "$tmp/ledgers/core-nt-001.json"
test -z "$(find "$tmp/scratch" -mindepth 1 -print -quit)"

echo 'Kraken shard restart test passed'
