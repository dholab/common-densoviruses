#!/usr/bin/env python3
"""Freeze bounded strong-densovirus campaigns; this command never submits jobs."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
STAGING = '/staging/groups/oconnor_group/32783/strong-densovirus-follow-up'
SMOKE = {'SRR22753756', 'SRR1754483', 'SRR1754708', 'SRR28572122',
         'SRR30615066', 'SRR25288724', 'SRR12179528', 'ERR16024393', 'SRR10917245',
         'SRR23442248'}
QUEUE_FIELDS = ['run_accession', 'cpus', 'memory_mb', 'disk_kib', 'expected_bytes']
METHOD_VERSION = 'strong-densovirus-stream-support-v3'
VALIDATOR_VERSION = 'strong-densovirus-bounded-validation-v2'
RESOURCE_FIELDS = ['run_accession', 'source_disk_kib', 'estimated_fastq_bytes',
                   'acquisition_peak_bytes', 'analysis_peak_bytes', 'requested_disk_kib']
RESOURCE_POLICY = {
    'version': 'full-read-scratch-v2',
    'fastq_estimate': 'max(7*expected_bytes, 2*bases+512*read_count)',
    'header_allowance': '256 bytes per record, allowing two records per reported read/spot regardless of declared layout',
    'acquisition_peak': 'expected_bytes+ceil(2.5*estimated_fastq_bytes)',
    'analysis_peak': '4*estimated_fastq_bytes for FASTQ, one full SAM and BAM/sort/candidate/assembler intermediates',
    'request': 'max(source disk, 40 GiB, ceil(1.25*max(acquisition_peak,analysis_peak))+10 GiB)',
    'headroom_percent': 25,
    'minimum_gib': 40,
    'fixed_overhead_gib': 10,
    'validation_state': 'After raw scratch reclamation, execute-local names/representatives/exact-median SQLite; 8 MiB page cache; temporary sorts on disk.',
    'sizing_source': 'https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump',
    'limits': 'Planning estimate, not a mathematical bound on arbitrary headers/secondary alignments; no silent maximum clamp; monitor actual usage.',
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def disk_estimate(row):
    """Budget live phases rather than reusing a mapped-only discovery estimate."""
    expected, bases, reads = (int(row[k]) for k in ('expected_bytes', 'bases', 'read_count'))
    fastq = max(7*expected, 2*bases + 512*reads)
    acquisition = expected + (5*fastq+1)//2
    analysis = 4*fastq
    peak = max(acquisition, analysis)
    requested = max(int(row['disk_kib'])*1024, 40*1024**3,
                    (5*peak+3)//4 + 10*1024**3)
    return dict(run_accession=row['run_accession'], source_disk_kib=row['disk_kib'],
                estimated_fastq_bytes=fastq, acquisition_peak_bytes=acquisition,
                analysis_peak_bytes=analysis, requested_disk_kib=(requested+1023)//1024)


def tsv(rows, fields, header=True):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n',
                            extrasaction='ignore')
    if header:
        writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def render(campaign, output, run=None, recovery=None):
    if run is not None and (campaign != 'smoke' or run not in SMOKE):
        raise ValueError('--run may select only one of the ten smoke controls; production cannot be filtered')
    source = ROOT/'manifests/strong-densovirus-sentinel.tsv'
    source_bytes = source.read_bytes()
    reader = csv.DictReader(io.StringIO(source_bytes.decode()), delimiter='\t')
    fields = reader.fieldnames
    rows = list(reader)
    runs = [row['run_accession'] for row in rows]
    if len(rows) != 125 or len(set(runs)) != 125 or not SMOKE <= set(runs):
        raise ValueError('expected exactly 125 unique frozen sentinel/context rows including smoke')
    for row in rows:
        if not re.fullmatch(r'[DES]RR[0-9]+', row['run_accession']):
            raise ValueError('invalid accession')
        if any(not row[key].isdigit() or int(row[key]) <= 0 for key in QUEUE_FIELDS[1:]+['bases','read_count']):
            raise ValueError(f'invalid resource estimate for {row["run_accession"]}')
    selection = {run} if run is not None else {'SRR23442248'} if campaign == 'smoke-blood' else {'SRR30615066'} if campaign == 'smoke-air' else SMOKE
    selected = [row for row in rows if campaign == 'production' or row['run_accession'] in selection]
    resources = [disk_estimate(row) for row in selected]
    queue = [dict(row, disk_kib=estimate['requested_disk_kib'])
             for row, estimate in zip(selected, resources)]
    output = output.resolve()
    # Condor submit syntax intentionally restricts paths to unquoted safe characters.
    if not re.fullmatch(r'[A-Za-z0-9_./-]+', str(output)):
        raise ValueError('output path contains unsupported submit-file characters')
    files = {
        'payload/manifest.tsv': tsv(selected, fields),
        'payload/strong_signal_archive.py': (ROOT/'src/densovirus_sra/strong_signal_archive.py').read_bytes(),
        'payload/reference-lock.json': (ROOT/'provenance/strong-densovirus-reference-lock.json').read_bytes(),
        'queue.tsv': tsv(queue, QUEUE_FIELDS, header=False),
        'resource-estimates.tsv': tsv(resources, RESOURCE_FIELDS),
    }
    if recovery is not None:
        if campaign != 'smoke' or run not in SMOKE:
            raise ValueError('recovery requires exactly one existing smoke control')
        transaction = Path(recovery['transaction'])
        if (transaction.parent != Path(STAGING)/'runs' or
                not re.fullmatch(r'\.'+run+r'\.txn\.[a-f0-9]{32}',transaction.name) or
                not re.fullmatch('[a-f0-9]{64}',recovery['fingerprint'])):
            raise ValueError('invalid recovery transaction/fingerprint')
        producer = Path(recovery['producer_campaign']).resolve()
        frozen = json.loads((producer/'campaign.json').read_text())
        for name, expected in frozen['payload_sha256'].items():
            if not (producer/name).is_file() or (producer/name).is_symlink() or digest((producer/name).read_bytes()) != expected:
                raise ValueError('frozen recovery producer checksum differs')
        source_manifest = (producer/'payload/manifest.tsv').read_bytes()
        matching = [r for r in csv.DictReader(io.StringIO(source_manifest.decode()),delimiter='\t')
                    if r.get('run_accession') == run]
        if matching != selected or (producer/'payload/reference-lock.json').read_bytes() != files['payload/reference-lock.json']:
            raise ValueError('recovery producer manifest/assets differ')
        files['payload/producer-worker.py'] = (producer/'payload/strong_signal_archive.py').read_bytes()
        files['payload/producer-manifest.tsv'] = source_manifest
        recovery = dict(transaction=str(transaction),fingerprint=recovery['fingerprint'],
                        producer_campaign=str(producer),producer_worker_sha256=digest(files['payload/producer-worker.py']))
    checks = ''.join(f'{digest(data)}  {Path(name).name}\n' for name, data in sorted(files.items())
                     if name.startswith('payload/'))
    files['payload/payload.sha256'] = checks.encode()
    files['launch.sh'] = f'''#!/usr/bin/env bash
set -euo pipefail
: "${{_CONDOR_SCRATCH_DIR:?execute-local scratch is required}}"
cd "$_CONDOR_SCRATCH_DIR/payload"
sha256sum --strict --check payload.sha256
exec python3 strong_signal_archive.py run --manifest manifest.tsv --lock reference-lock.json \\
  --run "$1" --assets {STAGING}/assets \\
  --staging-root {STAGING}/runs --scratch-root "$_CONDOR_SCRATCH_DIR"
'''.encode()
    if recovery is not None:
        files['launch.sh'] = f'''#!/usr/bin/env bash
set -euo pipefail
: "${{_CONDOR_SCRATCH_DIR:?execute-local scratch is required}}"
cd "$_CONDOR_SCRATCH_DIR/payload"
sha256sum --strict --check payload.sha256
exec python3 strong_signal_archive.py recover --manifest producer-manifest.tsv --lock reference-lock.json \\
  --run "$1" --fingerprint {recovery['fingerprint']} --producer-worker producer-worker.py \\
  --transaction {recovery['transaction']} --assets {STAGING}/assets --staging-root {STAGING}/runs
'''.encode()
    metadata = dict(schema='strong-densovirus-campaign-v3', campaign=campaign,
                    method_version=METHOD_VERSION, validator_version=VALIDATOR_VERSION, resource_policy=RESOURCE_POLICY,
                    recovery=recovery,
                    source_manifest='manifests/strong-densovirus-sentinel.tsv',
                    source_manifest_sha256=digest(source_bytes), run_count=len(selected),
                    runs=[r['run_accession'] for r in selected], max_materialize=25,
                    asset_root=f'{STAGING}/assets', result_root=f'{STAGING}/runs',
                    payload_sha256={name: digest(data) for name, data in files.items()},
                    production_gate='All ten smoke transactions, including supplemental SRR23442248 whole blood, must validate with acceptable method/resource evidence before production submission.')
    files['campaign.json'] = (json.dumps(metadata, sort_keys=True, indent=2)+'\n').encode()
    submit = f'''# Generated by scripts/render_strong_densovirus_campaign.py; never queue denominator rows.
universe = vanilla
initialdir = {output}
executable = {output}/launch.sh
+AccountingGroup = "Pathology_OConnor"
+StrongDensovirusCampaign = "{campaign}"
+StrongDensovirusMethodVersion = "{METHOD_VERSION}"
+StrongDensovirusValidatorVersion = "{VALIDATOR_VERSION}"
+StrongDensovirusManifestSHA256 = "{digest(source_bytes)}"
+StrongDensovirusRun = "$(run_accession)"
requirements = (Target.HasCHTCStaging == True) && (Arch == "X86_64")
max_materialize = 25
max_idle = 25
max_retries = 2
retry_until = (ExitCode == 0) || (ExitCode == 20)
on_exit_hold = (ExitBySignal =?= True) || ((ExitCode =!= 0) && (ExitCode =!= 10)) || ((ExitCode == 10) && (NumJobStarts >= 3))
on_exit_hold_reason = strcat("strong densovirus failed: exit=", string(ExitCode), " starts=", string(NumJobStarts))
periodic_release = False
allowed_execute_duration = 86400
request_cpus = $(cpus)
request_memory = $(memory_mb)MB
request_disk = $(disk_kib)KB
+ExpectedInputBytes = $(expected_bytes)
output = {output}/logs/$(run_accession).$(Cluster).$(Process).out
error = {output}/logs/$(run_accession).$(Cluster).$(Process).err
log = {output}/logs/$(run_accession).$(Cluster).$(Process).log
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_executable = True
transfer_input_files = {output}/payload
transfer_output_files = ""
arguments = "$(run_accession)"
queue {','.join(QUEUE_FIELDS)} from {output}/queue.tsv
'''
    files['follow-up.sub'] = submit.encode()
    # Existing snapshots cannot silently drift after submission or source changes.
    for name, data in files.items():
        path = output/name
        if path.exists() and path.read_bytes() != data:
            raise ValueError(f'refusing to change frozen campaign file: {path}')
    for name, data in files.items():
        path = output/name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    (output/'launch.sh').chmod(0o755)
    (output/'logs').mkdir(exist_ok=True)
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', choices=('smoke', 'smoke-blood', 'smoke-air', 'production'), required=True)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--run', help='Render one existing smoke control for a bounded retry; smoke only')
    parser.add_argument('--recover-transaction',type=Path)
    parser.add_argument('--producer-campaign',type=Path)
    parser.add_argument('--expected-fingerprint')
    args = parser.parse_args()
    # Preserve the already-submitted nine-run snapshot and its original gate.
    name = {'smoke': 'smoke-with-blood-stream-v3', 'production': 'production-with-blood-stream-v3',
            'smoke-blood': 'smoke-blood-stream-v3', 'smoke-air': 'smoke-air-stream-v3'}[args.campaign]
    if args.run is not None: name = f'smoke-{args.run}-stream-v3'
    recovery = None
    recovery_values = [args.recover_transaction,args.producer_campaign,args.expected_fingerprint]
    if any(value is not None for value in recovery_values):
        if not all(value is not None for value in recovery_values):
            parser.error('recovery requires transaction, producer campaign and independently pinned fingerprint')
        recovery = dict(transaction=args.recover_transaction,producer_campaign=args.producer_campaign,
                        fingerprint=args.expected_fingerprint)
        name = f'smoke-{args.run}-validation-v3'
    output = args.output or ROOT/f'campaigns/strong-densovirus-{name}'
    result = render(args.campaign, output, args.run, recovery)
    print(f'Rendered {result["run_count"]} {args.campaign} runs: {output}/follow-up.sub')


if __name__ == '__main__':
    main()
