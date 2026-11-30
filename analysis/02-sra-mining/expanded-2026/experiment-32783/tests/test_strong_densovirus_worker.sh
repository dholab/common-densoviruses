#!/usr/bin/env bash
# Network-free acquisition double; minimap2/samtools/MEGAHIT are real pinned tools.
set -euo pipefail
export STRONG_WORKER_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
python - "$@" <<'PY'
import csv, hashlib, json, os, random, shutil, subprocess, tempfile, unittest
from pathlib import Path
ROOT=Path(os.environ['STRONG_WORKER_ROOT'])
WORKER=ROOT/'worker/run_strong_densovirus_follow_up.sh'
VALIDATE=ROOT/'worker/validate_strong_densovirus_result.sh'
CANON=Path('/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/assets')
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

class Worker(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp=tempfile.TemporaryDirectory(prefix='strong-worker-test-',dir=os.environ.get('STRONG_WORKER_TEST_TMPDIR'))
        cls.base=Path(cls.temp.name); cls.assets=cls.base/'assets'; cls.assets.mkdir()
        cls.runtime=CANON/'runtime.sif'
        rng=random.Random(327834); dna=lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        common=dna(600); flank=dna(900)
        # The competitor is a close but distinct sequence, with an exact shared locus.
        mutate=lambda s: ''.join(('ACGT'[('ACGT'.index(c)+1)%4] if i%31==0 else c) for i,c in enumerate(s))
        cls.seqs={'target':flank+common+dna(900),'other':mutate(flank)+common+dna(900),
                  'vector':dna(2400),'adapter':'CTGTCTCTTATACACATCT','marker':dna(2400)}
        cls.roles={'target':'focal','other':'densovirus_competitor','vector':'vector_control',
                   'adapter':'adapter','marker':'arthropod_mitochondrial_marker'}
        fasta=cls.assets/'competitive.fasta'; fasta.write_text(''.join(f'>{k}\n{v}\n' for k,v in cls.seqs.items()))
        cls.exec(['samtools','faidx',str(fasta)])
        cls.exec(['minimap2','-x','sr','-d',str(cls.assets/'competitive.sr.mmi'),str(fasta)])
        fields=['reference_id','role','length','sequence_sha256']
        with (cls.assets/'reference-metadata.tsv').open('w') as h:
            w=csv.DictWriter(h,fields,delimiter='\t'); w.writeheader()
            for k,v in cls.seqs.items(): w.writerow(dict(reference_id=k,role=cls.roles[k],length=len(v),sequence_sha256=hashlib.sha256(v.encode()).hexdigest()))
        canonical=json.loads((ROOT/'provenance/strong-densovirus-reference-lock.json').read_text())
        lock={'schema':'strong-densovirus-assets-v1','runtime':canonical['runtime'],
              'expected_index_sha256':sha(cls.assets/'competitive.sr.mmi'),
              'metadata_sha256':sha(cls.assets/'reference-metadata.tsv'),
              'records':[dict(reference_id=k,role=cls.roles[k],length=len(v),sequence_sha256=hashlib.sha256(v.encode()).hexdigest()) for k,v in cls.seqs.items()]}
        cls.lock=cls.base/'lock.json'; cls.lock.write_text(json.dumps(lock))
        shutil.copyfile(cls.lock,cls.assets/'reference-lock.json')
        # One shared fixture image; never copy per test case.
        shutil.copyfile(cls.runtime,cls.assets/'runtime.sif')
        names=['competitive.fasta','competitive.fasta.fai','competitive.sr.mmi','runtime.sif','reference-lock.json','reference-metadata.tsv']
        (cls.assets/'assets.json').write_text(json.dumps({'schema':'strong-densovirus-assets-transaction-v1','status':'validated',
            'lock_sha256':sha(cls.lock),'files':{n:sha(cls.assets/n) for n in names}}))
        cls.wrapper=cls.base/'acquisition'; cls.wrapper.write_text('''#!/usr/bin/env python3
import json, os, pathlib, shutil, signal, stat, subprocess, sys, time
args=sys.argv[1:]; tool=next(i for i,x in enumerate(args) if x.endswith('.sif'))+1
cmd=args[tool:]; fixture=pathlib.Path(os.environ['FIXTURE'])
if cmd[0]=='prefetch':
    if (fixture/'acquisition-failure').exists(): sys.exit(7)
    out=pathlib.Path(cmd[cmd.index('--output-directory')+1])/cmd[-1]; out.mkdir(parents=True); (out/(cmd[-1]+'.sra')).write_text('SRA')
    if (fixture/'interrupt').exists():
        os.kill(os.getppid(),signal.SIGTERM); time.sleep(5)
elif cmd[0]=='fasterq-dump':
    out=pathlib.Path(cmd[cmd.index('-O')+1]); out.mkdir(exist_ok=True)
    for p in fixture.glob('*.fastq'): shutil.copyfile(p,out/p.name)
    if (fixture/'extraction-failure').exists(): sys.exit(7)
elif cmd[0]=='minimap2' and (fixture/'method-failure').exists(): sys.exit(9)
elif cmd[0]=='minimap2' and 'map-ont' in cmd and any(x.endswith('.mmi') for x in cmd): sys.exit(85)
elif cmd[0]=='minimap2' and '-ax' in cmd and any(x.endswith('assembly.contigs.fasta') for x in cmd):
    if (fixture/'support-interrupt').exists():
        if (fixture/'support-child').exists():
            child=subprocess.Popen(['sleep','60'])
            (fixture/'support-child-pid').write_text(str(child.pid))
        os.kill(os.getppid(),signal.SIGTERM); time.sleep(10)
    if (fixture/'enforce-disk-lifetimes').exists():
        scratch=pathlib.Path.cwd()
        obsolete=[str(p.relative_to(scratch)) for p in scratch.rglob('*')
                  if p.is_file() and (p.suffix in {'.sam','.bam','.sra'} or p.name=='candidates.fastq')]
        if (scratch/'megahit').exists(): obsolete.append('megahit')
        streaming=stat.S_ISFIFO(os.fstat(1).st_mode)
        if obsolete or not streaming:
            print('disk-lifetime violation: '+json.dumps(dict(obsolete=obsolete,streaming=streaming)),file=sys.stderr)
            sys.exit(86)
    result=subprocess.call(['apptainer',*args])
    sys.exit(9 if (fixture/'support-producer-failure').exists() else result)
else: sys.exit(subprocess.call(['apptainer',*args]))
'''); cls.wrapper.chmod(0o755)

    @classmethod
    def exec(cls,args):
        subprocess.run(['apptainer','exec','--bind',f'{cls.base.resolve()}:{cls.base}',str(cls.runtime),*args],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    @classmethod
    def tearDownClass(cls): cls.temp.cleanup()
    def setUp(self):
        self.case=self.base/self._testMethodName; self.case.mkdir(); self.scratch=self.case/'scratch'; self.stage=self.case/'stage'
        self.fixture=self.case/'fixture'; self.fixture.mkdir()
        self.manifest=self.case/'manifest.tsv'; self.manifest.write_text('run_accession\tlayout\tpreset\tcpus\tbiosample\tbioproject\nSRR99999999\tSE\tsr\t1\tSAMN1\tPRJNA1\n')
    def fastq(self,reads,suffix=''):
        (self.fixture/f'SRR99999999{suffix}.fastq').write_text(''.join(f'@{n}\n{s}\n+\n'+('I'*len(s))+'\n' for n,s in reads))
    def run_worker(self):
        return subprocess.run(['bash',str(WORKER),'--manifest',str(self.manifest),'--run','SRR99999999',
            '--assets',str(self.assets),'--lock',str(self.lock),'--staging-root',str(self.stage),
            '--scratch-root',str(self.scratch),'--apptainer',str(self.wrapper)],env={**os.environ,'FIXTURE':str(self.fixture)},capture_output=True,text=True)
    def result(self): return self.stage/'SRR99999999'
    def assert_clean(self):
        self.assertFalse(list(self.scratch.rglob('*.fastq'))); self.assertFalse(list(self.scratch.rglob('*.sra')))
        self.assertFalse(list(self.stage.rglob('*.fastq'))); self.assertFalse(list(self.stage.rglob('*.sra')))
    def test_single_competition_dedup_carryover_and_assembly(self):
        reads=[(f'true{i}',self.seqs['target'][i:i+150]) for i in range(0,700,10)]
        reads += [('carryover',self.seqs['target'][:150]),('closer',self.seqs['other'][:150]),
                  ('ambiguous',self.seqs['target'][1100:1250]),('vector',self.seqs['vector'][:150]),
                  ('adapter','A'*50+self.seqs['adapter']+'G'*50),('marker',self.seqs['marker'][:150])]
        self.fastq(reads); r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        data=json.loads((self.result()/'metrics.json').read_text())
        self.assertEqual(data['duplicate_templates'],1)
        with (self.result()/'templates.tsv').open() as handle:
            rows={x['template']:x for x in csv.DictReader(handle,delimiter='\t')}
        self.assertEqual(json.loads(rows['closer']['best_references']),['other'])
        self.assertEqual(json.loads(rows['ambiguous']['best_references']),['other','target'])
        self.assertEqual(rows['carryover']['fragment_sha256'],rows['true0']['fragment_sha256'])
        self.assertTrue((self.result()/'assembly.contigs.fasta').stat().st_size)
        markers=json.loads((self.result()/'contamination.json').read_text())
        self.assertGreater(markers['adapter_read_hits'],0)
        self.assertIn('not total host',markers['scope'])
        sam=subprocess.check_output(['apptainer','exec','--bind',str(self.base),str(self.runtime),'samtools','view',str(self.result()/'mapped.bam')],text=True)
        self.assertTrue(any(int(x.split('\t')[1])&256 for x in sam.splitlines()))
        before=(self.result()/'checksums.sha256').read_bytes(); self.assertEqual(self.run_worker().returncode,0)
        self.assertEqual(before,(self.result()/'checksums.sha256').read_bytes()); self.assert_clean()
    def test_paired_mates_and_orphans(self):
        self.manifest.write_text(self.manifest.read_text().replace('\tSE\t','\tPE\t'))
        rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
        self.fastq([('pair/1',self.seqs['target'][:150])],'_1')
        self.fastq([('pair/2',rc(self.seqs['target'][250:400]))],'_2')
        self.fastq([('orphan',self.seqs['other'][100:250])])
        r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        self.assertEqual(json.loads((self.result()/'metrics.json').read_text())['mapped_templates'],2)
        self.assertEqual(json.loads((self.result()/'contamination.json').read_text())['total_reads'],3)
        self.assert_clean()
    def test_no_hits_valid(self):
        self.fastq([('none','A'*150)]); r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        self.assertEqual(json.loads((self.result()/'status.json').read_text())['status'],'no_hits'); self.assert_clean()
    def test_support_stream_reclaims_obsolete_full_library_intermediates(self):
        # The real pinned mapper/assembler must succeed under a quota guard
        # that rejects duplicate full-library SAMs and obsolete scratch.
        reads=[(f'true{i}',self.seqs['target'][i:i+150]) for i in range(0,700,10)]
        reads += [(f'none{i}','A'*150) for i in range(1000)]
        self.fastq(reads); (self.fixture/'enforce-disk-lifetimes').touch()
        r=self.run_worker()
        self.assertEqual(r.returncode,0,(self.result()/'commands.log').read_text()[-2500:])
        assembly=json.loads((self.result()/'assembly.json').read_text())
        self.assertGreater(assembly['contig_count'],0)
        self.assertGreater(assembly['support']['mapped_records'],0)
        self.assertLess(assembly['support']['mapped_records'],len(reads))
        self.assertEqual(self.validate_result().returncode,0)
        self.assert_clean()

    def test_support_stream_late_producer_failure_is_not_published_as_success(self):
        self.fastq([(f'a{i}',self.seqs['target'][i:i+150]) for i in range(0,700,10)])
        (self.fixture/'support-producer-failure').touch()
        r=self.run_worker(); self.assertEqual(r.returncode,20,r.stderr)
        status=json.loads((self.result()/'status.json').read_text())
        self.assertEqual(status['status'],'method_failure'); self.assertEqual(status['stage'],'assembly')
        self.assertEqual({p.name for p in self.result().iterdir()},
                         {'status.json','method.json','commands.log','checksums.sha256'})
        self.assertEqual(self.validate_result().returncode,0)
        self.assert_clean()

    def test_corrected_version_supersedes_legacy_failure_without_force(self):
        self.fastq([('none','A'*150)]); (self.fixture/'method-failure').touch()
        legacy=ROOT/'campaigns/strong-densovirus-smoke/payload/strong_signal_archive.py'
        args=['python',str(legacy),'run','--manifest',str(self.manifest),'--run','SRR99999999',
              '--assets',str(self.assets),'--lock',str(self.lock),'--staging-root',str(self.stage),
              '--scratch-root',str(self.scratch),'--apptainer',str(self.wrapper)]
        env={**os.environ,'FIXTURE':str(self.fixture)}
        first=subprocess.run(args,env=env,capture_output=True,text=True)
        self.assertEqual(first.returncode,20,first.stderr)
        before=(self.result()/'status.json').read_bytes()
        (self.fixture/'method-failure').unlink()
        cached=subprocess.run(args,env=env,capture_output=True,text=True)
        self.assertEqual(cached.returncode,20,cached.stderr)
        self.assertEqual((self.result()/'status.json').read_bytes(),before)
        r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        method=json.loads((self.result()/'method.json').read_text())
        self.assertEqual(method['method_version'],'strong-densovirus-stream-support-v3')
        self.assertEqual(method['validator_version'],'strong-densovirus-bounded-validation-v2')
        preserved=list((self.stage/'quarantine').glob('SRR99999999.*'))
        self.assertEqual(len(preserved),1)
        self.assertEqual((preserved[0]/'status.json').read_bytes(),before)
        current=(self.result()/'status.json').read_bytes()
        self.assertEqual(self.run_worker().returncode,0)
        self.assertEqual((self.result()/'status.json').read_bytes(),current)
        self.assert_clean()

    def test_validation_only_recovery_preserves_complete_producer_evidence(self):
        self.fastq([('none','A'*150)])
        r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        original={p.name:p.read_bytes() for p in self.result().iterdir()}
        status=json.loads(original['status.json'])
        transaction=self.stage/('.SRR99999999.txn.'+'a'*32)
        self.result().rename(transaction)
        command=['python',str(ROOT/'src/densovirus_sra/strong_signal_archive.py'),'recover',
            '--manifest',str(self.manifest),'--lock',str(self.lock),'--run','SRR99999999',
            '--fingerprint',status['fingerprint'],'--producer-worker',str(ROOT/'src/densovirus_sra/strong_signal_archive.py'),
            '--transaction',str(transaction),'--assets',str(self.assets),'--staging-root',str(self.stage),
            '--apptainer',str(self.wrapper)]
        env={**os.environ,'FIXTURE':str(self.fixture)}
        wrong=command.copy(); wrong[wrong.index('--fingerprint')+1]='0'*64
        rejected=subprocess.run(wrong,env=env,capture_output=True,text=True)
        self.assertEqual(rejected.returncode,20,rejected.stderr)
        self.assertTrue(transaction.exists()); self.assertFalse(self.result().exists())
        for _ in range(2):
            recovered=subprocess.run(command,env=env,capture_output=True,text=True)
            self.assertEqual(recovered.returncode,0,recovered.stderr)
            self.assertEqual({p.name:p.read_bytes() for p in self.result().iterdir()},original)
        self.assertFalse(transaction.exists())
        (self.fixture/'acquisition-failure').touch()
        self.assertEqual(self.run_worker().returncode,0)
        self.assertEqual({p.name:p.read_bytes() for p in self.result().iterdir()},original)
        self.assert_clean()

    def test_validation_only_recovery_rejects_corruption_without_publication(self):
        self.fastq([('none','A'*150)])
        r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        fingerprint=json.loads((self.result()/'status.json').read_text())['fingerprint']
        transaction=self.stage/('.SRR99999999.txn.'+'a'*32); self.result().rename(transaction)
        with (transaction/'templates.tsv').open('a') as handle: handle.write('corrupted\n')
        before={p.name:p.read_bytes() for p in transaction.iterdir()}
        command=['python',str(ROOT/'src/densovirus_sra/strong_signal_archive.py'),'recover',
            '--manifest',str(self.manifest),'--lock',str(self.lock),'--run','SRR99999999',
            '--fingerprint',fingerprint,'--producer-worker',str(ROOT/'src/densovirus_sra/strong_signal_archive.py'),
            '--transaction',str(transaction),'--assets',str(self.assets),'--staging-root',str(self.stage),
            '--apptainer',str(self.wrapper)]
        rejected=subprocess.run(command,env={**os.environ,'FIXTURE':str(self.fixture)},capture_output=True,text=True)
        self.assertEqual(rejected.returncode,20,rejected.stderr)
        self.assertFalse(self.result().exists())
        self.assertEqual({p.name:p.read_bytes() for p in transaction.iterdir()},before)
        self.assert_clean()

    def test_support_stream_interruption_terminates_producer_and_cleans_raw(self):
        self.fastq([(f'a{i}',self.seqs['target'][i:i+150]) for i in range(0,700,10)])
        (self.fixture/'support-interrupt').touch()
        r=self.run_worker(); self.assertEqual(r.returncode,10,r.stderr)
        status=json.loads((self.result()/'status.json').read_text())
        self.assertEqual(status['status'],'interrupted'); self.assertTrue(status['retryable'])
        self.assertEqual(status['stage'],'assembly')
        self.assertEqual(self.validate_result().returncode,0)
        self.assert_clean()

    def test_streaming_preserves_legacy_biological_metrics(self):
        self.fastq([(f'a{i}',self.seqs['target'][i:i+150]) for i in range(0,700,10)] +
                   [(f'none{i}','A'*150) for i in range(200)])
        legacy=ROOT/'campaigns/strong-densovirus-smoke/payload/strong_signal_archive.py'
        old_stage=self.case/'legacy-stage'
        old=subprocess.run(['python',str(legacy),'run','--manifest',str(self.manifest),
            '--run','SRR99999999','--assets',str(self.assets),'--lock',str(self.lock),
            '--staging-root',str(old_stage),'--scratch-root',str(self.scratch),
            '--apptainer',str(self.wrapper)],env={**os.environ,'FIXTURE':str(self.fixture)},
            capture_output=True,text=True)
        self.assertEqual(old.returncode,0,old.stderr)
        current=self.run_worker(); self.assertEqual(current.returncode,0,current.stderr)
        for name in ['metrics.json','contamination.json','coverage.tsv','consensus.fasta',
                     'templates.tsv','assembly.json','assembly.contigs.fasta','assembly-contigs.tsv']:
            self.assertEqual((self.result()/name).read_bytes(),
                             (old_stage/'SRR99999999'/name).read_bytes(),name)
        self.assert_clean()

    def test_support_stream_interruption_kills_descendants(self):
        self.fastq([(f'a{i}',self.seqs['target'][i:i+150]) for i in range(0,700,10)])
        (self.fixture/'support-interrupt').touch(); (self.fixture/'support-child').touch()
        r=self.run_worker(); self.assertEqual(r.returncode,10,r.stderr)
        pid=int((self.fixture/'support-child-pid').read_text())
        status=Path(f'/proc/{pid}/stat')
        live=status.exists() and status.read_text().split()[2] not in {'Z','X'}
        try:
            self.assertFalse(live,'interrupted producer left a live descendant holding its pipe/scratch')
        finally:
            if live: os.kill(pid,9)
        self.assert_clean()

    def test_acquisition_failure_retryable(self):
        (self.fixture/'acquisition-failure').touch(); r=self.run_worker(); self.assertEqual(r.returncode,10,r.stderr)
        self.assertTrue(json.loads((self.result()/'status.json').read_text())['retryable'])
        (self.fixture/'acquisition-failure').unlink(); self.fastq([('none','A'*150)])
        self.assertEqual(self.run_worker().returncode,0); self.assert_clean()
    def test_method_failure_explicit(self):
        self.fastq([('a',self.seqs['target'][:150])]); (self.fixture/'method-failure').touch()
        r=self.run_worker(); self.assertEqual(r.returncode,20,r.stderr)
        s=json.loads((self.result()/'status.json').read_text()); self.assertFalse(s['retryable']); self.assertEqual(s['stage'],'mapping')
        before=(self.result()/'status.json').read_bytes()
        (self.fixture/'method-failure').unlink()
        self.assertEqual(self.run_worker().returncode,20)
        self.assertEqual((self.result()/'status.json').read_bytes(),before)
        self.assert_clean()
    def test_stale_transaction_quarantined(self):
        stale=self.stage/'.SRR99999999.txn.dead'; stale.mkdir(parents=True); (stale/'status.json').write_text('{}')
        self.fastq([('none','A'*150)]); r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        self.assertTrue(list((self.stage/'quarantine').glob('*'))); self.assert_clean()
    def test_corrupt_result_rebuilt_and_validator_rejects(self):
        self.fastq([('none','A'*150)]); self.assertEqual(self.run_worker().returncode,0)
        (self.result()/'metrics.json').write_text('{}')
        v=subprocess.run(['bash',str(VALIDATE),'--result',str(self.result()),'--run','SRR99999999','--assets',str(self.assets)],capture_output=True)
        self.assertNotEqual(v.returncode,0)
        self.assertEqual(self.run_worker().returncode,0); self.assertTrue(list((self.stage/'quarantine').glob('*')))
        self.assert_clean()

    def test_truncated_fastq_fails_and_cleans_raw(self):
        self.fastq([('a',self.seqs['target'][:150])])
        path=self.fixture/'SRR99999999.fastq'; path.write_text(path.read_text()[:-20])
        r=self.run_worker(); self.assertEqual(r.returncode,20,r.stderr)
        self.assertEqual(json.loads((self.result()/'status.json').read_text())['stage'],'input_validation')
        self.assert_clean()
    def test_stale_raw_scratch_removed_on_restart(self):
        stale=self.scratch/'.strong-SRR99999999-abandoned'; stale.mkdir(parents=True)
        (stale/'old.sra').write_text('raw'); (stale/'old.fastq').write_text('raw')
        self.fastq([('none','A'*150)]); r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        self.assertFalse(stale.exists()); self.assert_clean()
    def test_rehashed_wrong_bam_fails_validation(self):
        self.fastq([('none','A'*150)]); self.assertEqual(self.run_worker().returncode,0)
        (self.result()/'mapped.bam').write_text('not BAM')
        checksum=self.result()/'checksums.sha256'
        lines=checksum.read_text().splitlines()
        checksum.write_text(''.join((sha(self.result()/'mapped.bam')+'  mapped.bam' if line.endswith('  mapped.bam') else line)+'\n' for line in lines))
        v=subprocess.run(['bash',str(VALIDATE),'--result',str(self.result()),'--run','SRR99999999','--assets',str(self.assets)],capture_output=True)
        self.assertNotEqual(v.returncode,0)
    def test_rehashed_missing_coverage_rows_fails_schema(self):
        self.fastq([('none','A'*150)]); self.assertEqual(self.run_worker().returncode,0)
        path=self.result()/'coverage.tsv'; path.write_text(path.read_text().splitlines()[0]+'\n')
        checksum=self.result()/'checksums.sha256'
        checksum.write_text(''.join((sha(path)+'  coverage.tsv' if line.endswith('  coverage.tsv') else line)+'\n' for line in checksum.read_text().splitlines()))
        v=subprocess.run(['bash',str(VALIDATE),'--result',str(self.result()),'--run','SRR99999999','--assets',str(self.assets)],capture_output=True)
        self.assertNotEqual(v.returncode,0)

    def test_long_read_preset_uses_fasta_and_skips_megahit(self):
        self.manifest.write_text(self.manifest.read_text().replace('\tsr\t','\tmap-ont\t'))
        self.fastq([('ont',self.seqs['target'])])
        r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        self.assertEqual(json.loads((self.result()/'metrics.json').read_text())['mapped_templates'],1)
        assembly=json.loads((self.result()/'assembly.json').read_text())
        self.assertEqual(assembly['status'],'not_applicable_long_read')
        method=json.loads((self.result()/'method.json').read_text())
        self.assertEqual(method['mapping'][1],'map-ont')
        self.assertEqual(method['mapping_reference'],'competitive.fasta')
        self.assert_clean()
    def test_asset_failure_still_removes_abandoned_raw(self):
        stale=self.scratch/'.strong-SRR99999999-abandoned'; stale.mkdir(parents=True)
        (stale/'old.sra').write_text('raw')
        moved=self.assets/'competitive.fasta.hidden'
        (self.assets/'competitive.fasta').rename(moved)
        try:
            r=self.run_worker(); self.assertEqual(r.returncode,20,r.stderr)
            self.assertFalse(stale.exists()); self.assert_clean()
            self.assertEqual(json.loads((self.result()/'status.json').read_text())['stage'],'asset_validation')
        finally:
            moved.rename(self.assets/'competitive.fasta')

    def test_extraction_failure_removes_sra_and_partial_fastq(self):
        self.fastq([('a','A'*150)]); (self.fixture/'extraction-failure').touch()
        r=self.run_worker(); self.assertEqual(r.returncode,10,r.stderr)
        self.assertEqual(json.loads((self.result()/'status.json').read_text())['status'],'acquisition_failure')
        self.assert_clean()
    def test_interruption_cleans_raw_and_is_retryable(self):
        (self.fixture/'interrupt').touch()
        r=self.run_worker(); self.assertEqual(r.returncode,10,r.stderr)
        self.assertEqual(json.loads((self.result()/'status.json').read_text())['status'],'interrupted')
        self.assert_clean()
    def test_fasterq_temporary_directory_is_execute_local(self):
        self.fastq([('none','A'*150)]); r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        commands=[]
        for line in (self.result()/'commands.log').read_text().splitlines():
            try: commands.append(json.loads(line))
            except json.JSONDecodeError: pass
        command=next(c for c in commands if isinstance(c,list) and c[0]=='fasterq-dump')
        self.assertIn('-t',command)
        self.assertTrue(Path(command[command.index('-t')+1]).is_relative_to(self.scratch))
        self.assert_clean()

    def test_canonical_staged_assets_use_explicit_physical_binds(self):
        sequences={}; name=None
        for line in (CANON/'competitive.fasta').read_text().splitlines():
            if line.startswith('>'): name=line[1:].split()[0]; sequences[name]=''
            else: sequences[name]+=line.strip()
        self.fastq([('target',sequences['PQ335166.1'][1000:1150]),
                    ('insect',sequences['NC_001709.1'][1000:1150])])
        self.assets=CANON; self.lock=ROOT/'provenance/strong-densovirus-reference-lock.json'
        r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        metrics=json.loads((self.result()/'metrics.json').read_text())
        self.assertEqual(metrics['mapped_templates'],2)
        self.assertGreater(metrics['viral_candidate_templates'],0)
        self.assertIn('arthropod_marker',metrics['marker_read_counts'])
        self.assert_clean()

    def rehash_result(self):
        (self.result()/'checksums.sha256').write_text(''.join(
            sha(p)+'  '+p.name+'\n' for p in sorted(self.result().iterdir()) if p.name!='checksums.sha256'))
    def validate_result(self):
        return subprocess.run(['bash',str(VALIDATE),'--result',str(self.result()),
            '--run','SRR99999999','--assets',str(self.assets)],capture_output=True,text=True)
    def test_rehashed_corrupt_index_rejects_idxstats_fallback(self):
        self.fastq([('a',self.seqs['target'][:150])]); r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        (self.result()/'mapped.bam.bai').write_bytes(b'not an index'); self.rehash_result()
        validation=self.validate_result()
        self.assertNotEqual(validation.returncode,0,validation.stderr)
    def test_rehashed_semantic_inconsistencies_rejected(self):
        self.fastq([(f'a{i}',self.seqs['target'][i:i+150]) for i in range(0,700,10)])
        r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        self.assertTrue((self.result()/'consensus.fasta').stat().st_size)
        self.assertTrue((self.result()/'assembly.contigs.fasta').stat().st_size)
        baseline=self.case/'baseline'; shutil.copytree(self.result(),baseline)
        def change_json(filename,key,value):
            path=self.result()/filename; data=json.loads(path.read_text()); data[key]=value; path.write_text(json.dumps(data))
        def change_feature():
            path=self.result()/'assembly-contigs.tsv'; lines=path.read_text().splitlines()
            fields=lines[1].split('\t'); fields[1]='1'; lines[1]='\t'.join(fields)
            path.write_text('\n'.join(lines)+'\n')
        mutations=[
            ('missing_callable_consensus',lambda:(self.result()/'consensus.fasta').write_text('')),
            ('negative_adapter_hits',lambda:change_json('contamination.json','adapter_read_hits',-1)),
            ('overlarge_adapter_hits',lambda:change_json('contamination.json','adapter_read_hits',1000)),
            ('wrong_adapter_fraction',lambda:change_json('contamination.json','adapter_read_fraction',0.5)),
            ('changed_input_denominator',lambda:change_json('contamination.json','total_reads',71)),
            ('noninteger_template_denominator',lambda:change_json('contamination.json','total_templates',70.0)),
            ('missing_denominator',lambda:change_json('contamination.json','marker_fraction_denominator',None)),
            ('negative_marker',lambda:change_json('contamination.json','marker_read_counts',{'focal':-1})),
            ('overlarge_marker',lambda:change_json('contamination.json','marker_template_counts',{'focal':1000})),
            ('overlarge_ambiguous_marker',lambda:change_json('contamination.json','ambiguous_marker_read_counts',{'focal':1000})),
            ('negative_marker_fraction',lambda:change_json('contamination.json','marker_read_fractions',{'focal':-1})),
            ('nan_marker_fraction',lambda:change_json('contamination.json','marker_read_fractions',{'focal':float('nan')})),
            ('mapped_count_mismatch',lambda:change_json('contamination.json','mapped_templates',0)),
            ('negative_candidates',lambda:change_json('assembly.json','candidate_reads',-1)),
            ('zero_candidates_with_contigs',lambda:change_json('assembly.json','candidate_reads',0)),
            ('overlarge_candidates',lambda:change_json('assembly.json','candidate_reads',1000)),
            ('impossible_assembly_support',lambda:change_json('assembly.json','support',{'mapped_records':1,'proper_pair_records':2})),
            ('missing_feature_table',lambda:(self.result()/'assembly-contigs.tsv').write_text('contig\tlength\tlongest_stop_free_orf_aa\texact_terminal_inverted_repeat_bp\n')),
            ('wrong_contig_length',change_feature),
        ]
        for name,mutate in mutations:
            with self.subTest(mutation=name):
                shutil.rmtree(self.result()); shutil.copytree(baseline,self.result())
                mutate(); self.rehash_result(); validation=self.validate_result()
                self.assertNotEqual(validation.returncode,0,name+' was accepted: '+validation.stderr)
        self.assert_clean()

    def test_rehashed_no_candidate_status_and_support_rejected(self):
        self.fastq([('none','A'*150)]); r=self.run_worker(); self.assertEqual(r.returncode,0,r.stderr)
        original=(self.result()/'assembly.json').read_text()
        for name,key,value in [('status','status','no_contigs'),
                               ('candidate_templates','candidate_templates',1),
                               ('support_without_contigs','support',{'mapped_records':1,'proper_pair_records':0})]:
            with self.subTest(mutation=name):
                data=json.loads(original); data[key]=value
                (self.result()/'assembly.json').write_text(json.dumps(data)); self.rehash_result()
                validation=self.validate_result()
                self.assertNotEqual(validation.returncode,0,name+' was accepted: '+validation.stderr)

unittest.main(verbosity=2)
PY
