#!/usr/bin/env bash
# Real-runtime integration tests; no network and no fake aligner.
set -euo pipefail
export STRONG_ASSET_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
python - <<'PY'
import copy, csv, hashlib, json, os, random, subprocess, tempfile, unittest
from pathlib import Path

ROOT = Path(os.environ['STRONG_ASSET_ROOT'])
SCRIPT = ROOT / 'scripts/provision_strong_densovirus_assets.sh'
LOCK = ROOT / 'provenance/strong-densovirus-reference-lock.json'
FIELDS = ['reference_id','accession_version','role','taxonomy','taxid','source_id',
          'source_record','length','sequence_sha256','description']
sha = lambda b: hashlib.sha256(b).hexdigest()

class Assets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='strong-assets-test-',
            dir=os.environ.get('STRONG_ASSET_TEST_TMPDIR'))
        cls.base = Path(cls.tmp.name)
        # Independent seeded sequences: one exact shared locus, two unique loci.
        rng = random.Random(32783)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        common = dna(600)
        cls.seqs = {'focal.1': dna(900)+common+dna(900),
                    'competitor.1': dna(900)+common+dna(900)}
        cls.source = cls.base / 'source.fa'
        cls.source.write_text(''.join(f'>{k}\n{v}\n' for k,v in cls.seqs.items()))
        cls.metadata = cls.base / 'metadata.tsv'
        records = [dict(zip(FIELDS, [k,k,'focal' if k=='focal.1' else 'densovirus_competitor',
                    'Viruses;Parvoviridae;Densovirinae','synthetic','fixture',k,len(v),
                    sha(v.encode()),'synthetic competition control'])) for k,v in cls.seqs.items()]
        with cls.metadata.open('w') as h:
            w=csv.DictWriter(h,FIELDS,delimiter='\t'); w.writeheader(); w.writerows(records)
        runtime = json.loads(LOCK.read_text())['runtime'] if LOCK.exists() else {
            'path':'/staging/groups/oconnor_group/32783/container/densovirus-sra-32783.sif',
            'sha256':'7daba423721877c1b896f0e3bb391cd2eacea1709fb627637f1eb5d3377a91b3',
            'versions':{'minimap2':'2.31-r1302','samtools':'1.24','prefetch':'3.4.1','fasterq-dump':'3.4.1'}}
        cls.lock = {'schema':'strong-densovirus-assets-v1','metadata_sha256':sha(cls.metadata.read_bytes()),
                    # Frozen from an independent -x sr build of the seeded fixture
                    # with the checksum-pinned minimap2 2.31 runtime.
                    'expected_index_sha256':'815ef3022978ff62ec8c5502921702624a5fa80a82a40b5bd8de01388ffac5a9',
                    'limits':{'max_records':500,'max_bases':2000000},'runtime':runtime,
                    'sources':[{'id':'fixture','path':str(cls.source),'url':None,
                                'sha256':sha(cls.source.read_bytes())}], 'records':records}

    @classmethod
    def tearDownClass(cls): cls.tmp.cleanup()

    def run_asset(self, lock=None, destination=None, extra=()):
        lock_path=self.base / f'lock-{self._testMethodName}.json'
        lock_path.write_text(json.dumps(lock or self.lock))
        return subprocess.run(['bash',str(SCRIPT),'--lock',str(lock_path),'--metadata',str(self.metadata),
                               '--destination',str(destination or self.base/self._testMethodName),*extra],
                              capture_output=True,text=True)

    def test_01_pinned_assets_build_and_unique_versus_shared_reads(self):
        dest=self.base/'valid'
        result=self.run_asset(destination=dest)
        self.assertEqual(result.returncode,0,result.stderr)
        manifest=json.loads((dest/'assets.json').read_text())
        self.assertEqual(manifest['status'],'validated')
        self.assertEqual(manifest['reference_count'],2)
        self.assertTrue((dest/'competitive.fasta.fai').stat().st_size>0)
        self.assertTrue((dest/'competitive.sr.mmi').stat().st_size>0)
        reads=self.base/'reads.fa'
        reads.write_text('>unique\n'+self.seqs['focal.1'][100:250]+'\n>shared\n'+self.seqs['focal.1'][1100:1250]+'\n')
        sam=subprocess.check_output(['apptainer','exec','--bind',str(self.base),str(dest/'runtime.sif'),'minimap2',
            '-ax','sr','-N','50','--secondary=yes',str(dest/'competitive.sr.mmi'),str(reads)],text=True,
            stderr=subprocess.DEVNULL)
        hits={}
        for line in sam.splitlines():
            if line.startswith('@'): continue
            f=line.split('\t'); flag=int(f[1])
            if flag & (4|2048): continue
            score=int(next(x[5:] for x in f[11:] if x.startswith('AS:i:')))
            hits.setdefault(f[0],[]).append((f[2],int(f[4]),score))
        best=lambda name: [h for h in hits[name] if h[2]==max(x[2] for x in hits[name])]
        self.assertEqual({h[0] for h in best('unique')},{'focal.1'})
        self.assertGreaterEqual(best('unique')[0][1],20)
        self.assertEqual({h[0] for h in best('shared')},{'focal.1','competitor.1'})
        self.assertTrue(all(h[1]==0 for h in best('shared')))
        # Assembly must execute inside the pinned worker runtime, not on the host.
        assembly_reads=self.base/'assembly-reads.fa'
        assembly_reads.write_text(''.join(f'>fragment_{i}\n{self.seqs["focal.1"][i:i+150]}\n'
                                         for i in range(0,2200,10)))
        assembled=subprocess.run(['apptainer','exec','--bind',str(self.base),str(dest/'runtime.sif'),'megahit','-r',str(assembly_reads),
            '-o',str(self.base/'assembly'),'-t','1','-m','100000000','--min-contig-len','200'],
            capture_output=True,text=True)
        self.assertEqual(assembled.returncode,0,assembled.stderr)
        contigs=(self.base/'assembly/final.contigs.fa').read_text()
        motif=self.seqs['focal.1'][1000:1200]
        reverse=motif.translate(str.maketrans('ACGT','TGCA'))[::-1]
        self.assertTrue(any(s in contigs.replace('\n','') for s in (motif,reverse)),
                        'assembly did not recover the synthetic locus in either orientation')
        # Corrupt reference index must invalidate an otherwise successful transaction.
        with (dest/'competitive.sr.mmi').open('ab') as h: h.write(b'corruption')
        result=self.run_asset(destination=dest,extra=('--validate-only',))
        self.assertNotEqual(result.returncode,0)
        self.assertIn('checksum',result.stderr.lower())

    def test_source_checksum_rejected_before_publication(self):
        lock=copy.deepcopy(self.lock); lock['sources'][0]['sha256']='0'*64
        result=self.run_asset(lock)
        self.assertNotEqual(result.returncode,0)
        self.assertIn('checksum',result.stderr.lower())
        self.assertFalse((self.base/self._testMethodName).exists())

    def test_index_with_correct_names_but_wrong_sequences_rejected(self):
        dest=self.base/'wrong-index'
        result=self.run_asset(destination=dest)
        self.assertEqual(result.returncode,0,result.stderr)
        impostor=self.base/'impostor.fa'
        impostor.write_text(''.join(f'>{k}\n'+('C'*len(v))+'\n' for k,v in self.seqs.items()))
        built=subprocess.run(['apptainer','exec','--bind',str(self.base),str(dest/'runtime.sif'),
            'minimap2','-x','sr','-d',str(dest/'competitive.sr.mmi'),str(impostor)],
            capture_output=True,text=True)
        self.assertEqual(built.returncode,0,built.stderr)
        manifest=json.loads((dest/'assets.json').read_text())
        manifest['files']['competitive.sr.mmi']=sha((dest/'competitive.sr.mmi').read_bytes())
        (dest/'assets.json').write_text(json.dumps(manifest))
        result=self.run_asset(destination=dest,extra=('--validate-only',))
        self.assertNotEqual(result.returncode,0,'valid index names concealed wrong sequence content')
        self.assertIn('index',result.stderr.lower())

    def test_missing_checksum_and_mutable_download_rejected(self):
        for checksum,url in [(None,'https://example.org/latest.fa'),('0'*64,'https://example.org/latest.fa')]:
            lock=copy.deepcopy(self.lock)
            lock['sources'][0].update(path='/missing/source',url=url,sha256=checksum)
            result=self.run_asset(lock,extra=('--download',))
            self.assertNotEqual(result.returncode,0)
            self.assertRegex(result.stderr.lower(),'checksum|mutable|immutable')

    def test_changed_flanks_preserving_all_probe_regions_rejected(self):
        dest=self.base/'probe-preserving-wrong-index'
        result=self.run_asset(destination=dest)
        self.assertEqual(result.returncode,0,result.stderr)
        impostor=self.base/'probe-preserving-impostor.fa'
        # Each fixture is 2400 nt; the provisioner's exact central probe is
        # [1125:1275]. Preserve it while changing both flanks and every minimizer
        # outside that locus. Names, lengths, and all current probes still match.
        impostor.write_text(''.join(f'>{k}\n'+('C'*1125)+v[1125:1275]+('C'*1125)+'\n'
                                    for k,v in self.seqs.items()))
        built=subprocess.run(['apptainer','exec','--bind',str(self.base),str(dest/'runtime.sif'),
            'minimap2','-x','sr','-d',str(dest/'competitive.sr.mmi'),str(impostor)],
            capture_output=True,text=True)
        self.assertEqual(built.returncode,0,built.stderr)
        manifest=json.loads((dest/'assets.json').read_text())
        manifest['files']['competitive.sr.mmi']=sha((dest/'competitive.sr.mmi').read_bytes())
        (dest/'assets.json').write_text(json.dumps(manifest))
        result=self.run_asset(destination=dest,extra=('--validate-only',))
        self.assertNotEqual(result.returncode,0,
                            'editable transaction checksum concealed modified non-probe index sequence')
        self.assertIn('checksum',result.stderr.lower())

    def test_duplicate_names_and_missing_labels_rejected(self):
        for field,value in [('reference_id','focal.1'),('taxonomy',''),('source_id','unknown')]:
            lock=copy.deepcopy(self.lock); lock['records'][1][field]=value
            result=self.run_asset(lock)
            self.assertNotEqual(result.returncode,0)
            self.assertFalse((self.base/self._testMethodName).exists())

    def test_missing_or_wrong_frozen_index_checksum_rejected(self):
        for checksum in (None,'0'*64):
            lock=copy.deepcopy(self.lock); lock['expected_index_sha256']=checksum
            result=self.run_asset(lock)
            self.assertNotEqual(result.returncode,0)
            self.assertIn('checksum',result.stderr.lower())
            self.assertFalse((self.base/self._testMethodName).exists())

    def test_runtime_and_sequence_checksums_enforced(self):
        for kind in ['runtime','sequence']:
            lock=copy.deepcopy(self.lock)
            if kind=='runtime': lock['runtime']['sha256']='0'*64
            else: lock['records'][0]['sequence_sha256']='0'*64
            result=self.run_asset(lock)
            self.assertNotEqual(result.returncode,0)
            self.assertIn('checksum',result.stderr.lower())

    def test_repository_policy_retains_five_focals_and_bounded_competitors(self):
        self.assertTrue(LOCK.exists(),'frozen reference lock is missing')
        lock=json.loads(LOCK.read_text()); records=lock['records']
        self.assertIn('megahit',lock['runtime']['versions'],'worker assembly runtime must be pinned')
        self.assertEqual({r['accession_version'] for r in records if r['role']=='focal'},
            {'NC_076998.1','PQ335166.1','OQ835745.1','MN968058.1','MN687954.1'})
        self.assertTrue({'densovirus_competitor','arthropod_marker','mammal_marker','vector','adapter'} <= {r['role'] for r in records})
        self.assertLess(sum(r['length'] for r in records),2000000)
        self.assertLess(max(r['length'] for r in records),30000)

unittest.main(verbosity=2)
PY
