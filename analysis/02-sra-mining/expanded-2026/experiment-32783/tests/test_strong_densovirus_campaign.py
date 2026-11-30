"""Bounded campaign contracts, including native scheduler expansion."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts/render_strong_densovirus_campaign.py'
SMOKE = {'SRR22753756', 'SRR1754483', 'SRR1754708', 'SRR28572122',
         'SRR30615066', 'SRR25288724', 'SRR12179528', 'ERR16024393', 'SRR10917245',
         'SRR23442248'}


def render(tmp_path, campaign):
    output = tmp_path / campaign
    result = subprocess.run([sys.executable, str(SCRIPT), '--campaign', campaign,
                             '--output', str(output)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return output


@pytest.mark.parametrize('campaign,count', [('smoke', 10), ('production', 125), ('smoke-blood', 1), ('smoke-air', 1)])
def test_exact_membership_and_resources(tmp_path, campaign, count):
    output = render(tmp_path, campaign)
    original = {r['run_accession']: r for r in csv.DictReader(
        (ROOT/'manifests/strong-densovirus-sentinel.tsv').open(), delimiter='\t')}
    selected = list(csv.DictReader((output/'payload/manifest.tsv').open(), delimiter='\t'))
    assert len(selected) == count
    expected = SMOKE if campaign == 'smoke' else {'SRR23442248'} if campaign == 'smoke-blood' else {'SRR30615066'} if campaign == 'smoke-air' else set(original)
    assert {r['run_accession'] for r in selected} == expected
    assert all(r == original[r['run_accession']] for r in selected)
    queue = list(csv.DictReader((output/'queue.tsv').open(), delimiter='\t',
                               fieldnames=['run_accession', 'cpus', 'memory_mb', 'disk_kib', 'expected_bytes']))
    assert len(queue) == count
    budgets = {r['run_accession']: r for r in csv.DictReader((output/'resource-estimates.tsv').open(), delimiter='\t')}
    for row, entry in zip(selected, queue):
        assert {k: v for k, v in entry.items() if k != 'disk_kib'} == {k: row[k] for k in entry if k != 'disk_kib'}
        assert int(entry['disk_kib']) == int(budgets[row['run_accession']]['requested_disk_kib'])
        assert int(entry['disk_kib']) >= int(row['disk_kib'])
    assert 'DRR812500' not in {r['run_accession'] for r in selected} if campaign == 'smoke' else True


def test_frozen_payload_and_no_binaries(tmp_path):
    output = render(tmp_path, 'smoke')
    payload = output/'payload'
    metadata = json.loads((output/'campaign.json').read_text())
    assert metadata['source_manifest_sha256'] == hashlib.sha256(
        (ROOT/'manifests/strong-densovirus-sentinel.tsv').read_bytes()).hexdigest()
    assert (payload/'strong_signal_archive.py').read_bytes() == (
        ROOT/'src/densovirus_sra/strong_signal_archive.py').read_bytes()
    assert (payload/'reference-lock.json').read_bytes() == (
        ROOT/'provenance/strong-densovirus-reference-lock.json').read_bytes()
    subprocess.run(['sha256sum', '--strict', '-c', 'payload.sha256'], cwd=payload, check=True)
    assert {p.name for p in payload.iterdir()} == {'strong_signal_archive.py',
        'manifest.tsv', 'reference-lock.json', 'payload.sha256'}
    launcher = (output/'launch.sh').read_text()
    assert 'sha256sum --strict --check payload.sha256' in launcher
    assert '--scratch-root "$_CONDOR_SCRATCH_DIR"' in launcher


def test_corrected_campaign_declares_bounded_validator_version(tmp_path):
    output = render(tmp_path, 'smoke')
    metadata = json.loads((output/'campaign.json').read_text())
    assert metadata['method_version'] == 'strong-densovirus-stream-support-v3'
    assert metadata['validator_version'] == 'strong-densovirus-bounded-validation-v2'


def test_recovery_campaign_is_single_run_and_pins_frozen_producer(tmp_path):
    output=tmp_path/'recovery'
    producer=ROOT/'campaigns/strong-densovirus-smoke-SRR22753756-stream-v2'
    transaction='/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs/.SRR22753756.txn.'+'a'*32
    extra=['--recover-transaction',transaction,'--producer-campaign',str(producer),
           '--expected-fingerprint','f'*64]
    result=subprocess.run([sys.executable,str(SCRIPT),'--campaign','smoke','--run','SRR22753756',
                           '--output',str(output),*extra],capture_output=True,text=True)
    assert result.returncode == 0,result.stderr
    metadata=json.loads((output/'campaign.json').read_text())
    assert metadata['run_count'] == 1
    assert metadata['recovery']['fingerprint'] == 'f'*64
    assert metadata['recovery']['transaction'] == transaction
    assert (output/'payload/producer-worker.py').read_bytes() == (producer/'payload/strong_signal_archive.py').read_bytes()
    assert (output/'payload/producer-manifest.tsv').read_bytes() == (producer/'payload/manifest.tsv').read_bytes()
    launch=(output/'launch.sh').read_text()
    assert ' recover ' in launch and ' run ' not in launch
    assert '--fingerprint '+('f'*64) in launch
    subprocess.run(['sha256sum','--strict','-c','payload.sha256'],cwd=output/'payload',check=True)
    rejected=subprocess.run([sys.executable,str(SCRIPT),'--campaign','production',
        '--output',str(tmp_path/'rejected'),*extra],capture_output=True,text=True)
    assert rejected.returncode != 0 and not (tmp_path/'rejected').exists()


def test_disk_budget_accounts_for_full_read_intermediates_and_headroom(tmp_path):
    output = render(tmp_path, 'production')
    estimates = output/'resource-estimates.tsv'
    assert estimates.is_file(), 'corrected disk budget must be frozen separately from source rows'
    rows = {r['run_accession']: r for r in csv.DictReader(estimates.open(), delimiter='\t')}
    # Hand-calculated from frozen metadata: F=max(7*compressed, 2*bases+512*reads),
    # four live FASTQ-equivalents plus 25% headroom and 10 GiB fixed overhead.
    expected = {
        'SRR30615066': (8846138052, 35384552208, 53679794),
        'SRR28572122': (29882174340, 119528697360, 156394815),
        'DRR812500': (764955971152, 3059823884608, 3745622338),
    }
    for run, (fastq_bytes, peak_bytes, request_kib) in expected.items():
        assert int(rows[run]['estimated_fastq_bytes']) == fastq_bytes
        assert int(rows[run]['analysis_peak_bytes']) == peak_bytes
        assert int(rows[run]['requested_disk_kib']) == request_kib


def test_single_smoke_retry_cannot_expand_or_filter_production(tmp_path):
    output = tmp_path/'human-retry'
    result = subprocess.run([sys.executable, str(SCRIPT), '--campaign', 'smoke',
                             '--run', 'SRR22753756', '--output', str(output)],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = list(csv.DictReader((output/'payload/manifest.tsv').open(), delimiter='\t'))
    assert [r['run_accession'] for r in rows] == ['SRR22753756']
    for campaign, run in [('production', 'SRR22753756'), ('smoke', 'DRR812500')]:
        result = subprocess.run([sys.executable, str(SCRIPT), '--campaign', campaign,
                                 '--run', run, '--output', str(tmp_path/'rejected')],
                                capture_output=True, text=True)
        assert result.returncode != 0
        assert not (tmp_path/'rejected').exists()


def test_staging_bounded_materialization_and_retries(tmp_path):
    output = render(tmp_path, 'production')
    submit = (output/'follow-up.sub').read_text()
    for required in ['universe = vanilla', 'Target.HasCHTCStaging == True',
                     'Arch == "X86_64"', 'max_materialize = 25', 'max_idle = 25',
                     'max_retries = 2', 'ExitCode == 20', 'NumJobStarts >= 3',
                     'request_cpus = $(cpus)', 'request_memory = $(memory_mb)MB',
                     'request_disk = $(disk_kib)KB', 'transfer_output_files = ""',
                     'periodic_release = False', 'allowed_execute_duration = 86400']:
        assert required in submit
    assert 'container_image' not in submit  # runtime is staged, never transferred
    assert '3705' not in submit
    launch = (output/'launch.sh').read_text()
    assert '/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/assets' in launch
    assert '/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs' in launch


@pytest.mark.skipif(shutil.which('condor_submit') is None, reason='requires native HTCondor')
@pytest.mark.parametrize('campaign,count', [('smoke', 10), ('production', 125), ('smoke-blood', 1), ('smoke-air', 1)])
def test_native_dry_run(tmp_path, campaign, count):
    output = render(tmp_path, campaign)
    ads = output/'dry-run.ads'
    result = subprocess.run(['condor_submit', '-dry-run', str(ads), str(output/'follow-up.sub')],
                            cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    content = ads.read_text()
    assert f'{count} job(s)' in result.stdout
    assert 'TransferOutput=""' in content
    assert 'HasCHTCStaging' in content
    assert 'JobMaterializeMaxIdle=25' in content
    # A factory dry run writes only the cluster ad. Disable factory mode for a
    # second native parse to inspect every inherited per-process resource ad.
    subprocess.run(['condor_submit', '-dry-run', str(ads), '-append', 'max_materialize =',
                    '-append', 'max_idle =', str(output/'follow-up.sub')], check=True)
    inherited = {}
    expanded = []
    for block in ads.read_text().strip().split('\n\n'):
        attributes = dict(line.split('=', 1) for line in block.splitlines() if '=' in line)
        if not inherited:
            inherited = attributes.copy()
        if 'ProcId' in attributes:
            expanded.append(inherited | attributes)
        else:
            inherited.update(attributes)
    rows = list(csv.DictReader((output/'payload/manifest.tsv').open(), delimiter='\t'))
    budgets = {r['run_accession']: r for r in csv.DictReader((output/'resource-estimates.tsv').open(), delimiter='\t')}
    assert len(expanded) == count
    for row, ad in zip(rows, expanded):
        assert json.loads(ad['Arguments']) == row['run_accession']
        assert int(ad['RequestCpus']) == int(row['cpus'])
        assert int(ad['RequestMemory']) == int(row['memory_mb'])
        assert int(ad['RequestDisk']) == int(budgets[row['run_accession']]['requested_disk_kib'])
        assert int(ad['ExpectedInputBytes']) == int(row['expected_bytes'])
        assert ad['TransferOutput'] == '""'


def test_snapshot_cannot_drift_and_payload_tampering_rejected(tmp_path):
    output = render(tmp_path, 'smoke')
    manifest = output/'payload/manifest.tsv'
    manifest.write_text(manifest.read_text() + '\n')
    result = subprocess.run([sys.executable, str(SCRIPT), '--campaign', 'smoke',
                             '--output', str(output)], capture_output=True, text=True)
    assert result.returncode != 0
    assert 'refusing to change frozen campaign file' in result.stderr
    result = subprocess.run(['sha256sum', '--strict', '-c', 'payload.sha256'],
                            cwd=output/'payload', capture_output=True)
    assert result.returncode != 0


@pytest.mark.skipif(shutil.which('condor_status') is None, reason='requires native ClassAd evaluator')
def test_native_retry_and_hold_decisions(tmp_path):
    output = render(tmp_path, 'smoke')
    ads = output/'native.ads'
    subprocess.run(['condor_submit', '-dry-run', str(ads), str(output/'follow-up.sub')], check=True)
    native = dict(line.split('=', 1) for line in ads.read_text().splitlines() if '=' in line)
    decisions = []
    scenarios = [(0, 1, False), (10, 1, False), (10, 2, False), (10, 3, False),
                 (20, 1, False), (1, 1, False), (0, 1, True)]
    for code, attempts, signaled in scenarios:
        decisions.append('\n'.join([
            'MyType="Job"', f'ExitCode={code}', f'ExitBySignal={str(signaled).lower()}',
            f'NumJobStarts={attempts}', f'NumJobCompletions={attempts}',
            f'JobMaxRetries={native["JobMaxRetries"]}',
            f'OnExitHold={native["OnExitHold"]}', f'OnExitRemove={native["OnExitRemove"]}']))
    ads.write_text('\n\n'.join(decisions)+'\n')
    result = subprocess.run(['condor_status', '-ads', str(ads), '-af', 'OnExitHold', 'OnExitRemove'],
                            capture_output=True, text=True, check=True)
    # Hold takes precedence over removal; only acquisition exits can retry.
    assert result.stdout.splitlines() == ['false true', 'false false', 'false false',
                                          'true true', 'true true', 'true false', 'true true']
