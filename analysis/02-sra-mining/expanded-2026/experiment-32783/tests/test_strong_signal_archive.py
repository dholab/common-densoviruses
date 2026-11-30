"""Template assignment regressions: primary-only counting must fail these tests."""
import csv
import importlib
import json
from pathlib import Path


def module():
    return importlib.import_module('densovirus_sra.strong_signal_archive')


def record(name, ref='target', flag=0, score=100, mapq=60, seq='ACGT'*25, pos=1):
    return '\t'.join(map(str,[name,flag,ref,pos,mapq,'100M','*',0,0,seq,'I'*len(seq),f'AS:i:{score}']))+'\n'


def summarize(tmp_path, rows):
    refs={'target':'ACGT'*100, 'other':'ACGT'*100, 'vector':'ACGT'*100}
    roles={'target':{'role':'focal'}, 'other':{'role':'densovirus_competitor'},
           'vector':{'role':'vector_control'}}
    return module().summarize_sam(iter(rows), refs, roles, tmp_path)


def test_equal_best_secondary_is_ambiguous(tmp_path):
    result=summarize(tmp_path,[record('a'),record('a','other',256)])
    assert result['ambiguous_templates']==1
    assert result['unique_templates']==0
    rows=list(csv.DictReader((tmp_path/'templates.tsv').open(),delimiter='\t'))
    assert json.loads(rows[0]['best_references'])==['other','target']
    assert len(json.loads(rows[0]['alignments']))==2


def test_mates_join_and_cross_role_junction(tmp_path):
    result=summarize(tmp_path,[record('pair','target',65),record('pair','vector',129)])
    assert result['mapped_templates']==1
    assert result['junction_hypothesis_templates']==1
    assert result['ambiguous_templates']==1


def test_dedup_is_coordinate_orientation_and_sequence_sensitive(tmp_path):
    result=summarize(tmp_path,[record('a'),record('b'),record('c',seq='TGCA'*25),record('d',pos=2)])
    assert result['mapped_templates']==4
    assert result['deduplicated_templates']==3
    assert result['duplicate_templates']==1
    rows=list(csv.DictReader((tmp_path/'templates.tsv').open(),delimiter='\t'))
    assert rows[1]['duplicate_of']=='a'
    assert rows[0]['fragment_sha256']==rows[3]['fragment_sha256']


def test_low_primary_mapq_is_ambiguous_even_with_one_reference(tmp_path):
    result=summarize(tmp_path,[record('a',mapq=0)])
    assert result['ambiguous_templates']==1
    assert result['unique_templates']==0


def test_no_hits_has_zero_depth_and_empty_consensus(tmp_path):
    result=summarize(tmp_path,[])
    assert result['mapped_templates']==0
    assert (tmp_path/'consensus.fasta').read_text()==''
    rows=list(csv.DictReader((tmp_path/'coverage.tsv').open(),delimiter='\t'))
    assert len(rows)==3 and all(float(r['breadth_1x'])==0 for r in rows)


def test_secondary_sequence_star_does_not_lose_fragment(tmp_path):
    result=summarize(tmp_path,[record('a'),record('a','other',256,seq='*')])
    assert result['ambiguous_templates']==1
    row=next(csv.DictReader((tmp_path/'templates.tsv').open(),delimiter='\t'))
    assert len(row['fragment_sha256'])==64


def test_canonical_eve_role_is_assembly_candidate(tmp_path):
    m=module()
    result=m.summarize_sam(iter([record('eve','element')]),{'element':'ACGT'*100},
        {'element':{'role':'endogenous_viral_element'}},tmp_path)
    assert result['viral_candidate_templates']==1
    assert (tmp_path/'.candidate-names').read_text()=='eve\n'


def test_marker_read_counts_count_both_mates_and_equal_best_roles(tmp_path):
    result=summarize(tmp_path,[record('pair','target',65),record('pair','other',321),
                               record('pair','target',129)])
    assert result['marker_read_counts']=={'focal':2,'densovirus_competitor':1}
    assert result['ambiguous_marker_read_counts']=={'focal':1,'densovirus_competitor':1}


def test_deduplicated_consensus_requires_three_independent_molecules(tmp_path):
    reference='ACGT'*100
    rows=[]
    for i,name in enumerate(['a','b','c']):
        sequence=list(reference[i:i+100]); sequence[10-i]='T'
        rows.append(record(name,seq=''.join(sequence),pos=i+1))
        if name=='a': rows.append(record('a-copy',seq=''.join(sequence),pos=i+1))
    result=summarize(tmp_path,rows)
    assert result['deduplicated_templates']==3
    with (tmp_path/'coverage.tsv').open() as handle:
        coverage=next(csv.DictReader(handle,delimiter='\t'))
    assert int(coverage['callable_positions'])==98
    assert int(coverage['divergent_positions'])==1
    assert float(coverage['breadth_3x'])==0.245


def test_overlapping_mates_count_once_for_coverage(tmp_path):
    summarize(tmp_path,[record('pair',flag=65),record('pair',flag=129)])
    with (tmp_path/'coverage.tsv').open() as handle:
        coverage=next(csv.DictReader(handle,delimiter='\t'))
    assert float(coverage['mean_depth'])==0.25
    assert float(coverage['breadth_3x'])==0


def test_validator_binds_method_to_fingerprint(tmp_path):
    import hashlib
    import pytest
    m=module()
    method={'schema':'strong-densovirus-method-v1','scope':m.SCOPE,
            'row':{'run_accession':'SRR1'}}
    status={'schema':'strong-densovirus-result-v1','run_accession':'SRR1',
            'fingerprint':'0'*64,'status':'method_failure','retryable':False,
            'exit_code':20,'stage':'mapping','error':'test failure'}
    (tmp_path/'method.json').write_text(json.dumps(method))
    (tmp_path/'status.json').write_text(json.dumps(status))
    (tmp_path/'commands.log').touch()
    (tmp_path/'checksums.sha256').write_text(''.join(
        hashlib.sha256((tmp_path/name).read_bytes()).hexdigest()+'  '+name+'\n'
        for name in ['method.json','status.json','commands.log']))
    with pytest.raises(ValueError,match='fingerprint'):
        m.validate_result(tmp_path,'SRR1')


def test_terminal_inverted_repeat_reports_complete_length_beyond_100():
    row=module().assembly_features([('long_itr','A'*150+'AAA'+'T'*150)])[0]
    assert row['exact_terminal_inverted_repeat_bp']==150


def semantic_fixture(path, count=1, corruption=None):
    """Large valid tables without raw reads or an external runtime."""
    m=module()
    refs={'target':'ACGT'*100}; metadata={'target':{'role':'focal'}}
    metrics=m.summarize_sam(iter([record('first')]),refs,metadata,path)
    row=next(csv.DictReader((path/'templates.tsv').open(),delimiter='\t'))
    with (path/'templates.tsv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=m.TEMPLATE_FIELDS,delimiter='\t',lineterminator='\n')
        writer.writeheader()
        for i in range(count):
            current=dict(row,template=f'template-{i}',fragment_sha256=f'{i:064x}',insert_size=str(i+1))
            if i == count-1 and corruption == 'duplicate_name': current['template']='template-0'
            if i == count-1 and corruption == 'representative': current['duplicate_of']='template-0'
            if i == count-1 and corruption == 'large_insert': current['insert_size']=str(2**70)
            writer.writerow(current)
            if i == count-1 and corruption == 'width': handle.write('short\trow\n')
    for key in ['mapped_templates','unique_templates','deduplicated_templates','alignment_records',
                'primary_mapq20_records','viral_candidate_templates','deduplicated_viral_candidate_templates',
                'assembly_candidate_reads']:
        metrics[key]=count
    metrics.update(total_input_reads=count,total_input_templates=count,median_insert_size=(count+1)/2,
                   marker_template_counts={'focal':count},marker_read_counts={'focal':count})
    contamination=dict(scope=m.SCOPE,total_reads=count,total_templates=count,mapped_templates=count,
        junction_hypothesis_templates=0,marker_template_counts={'focal':count},marker_read_counts={'focal':count},
        ambiguous_marker_read_counts={},adapter_read_hits=0,adapter_read_fraction=0,
        marker_read_fractions={'focal':1},marker_fraction_denominator=m.MARKER_DENOMINATOR,
        unmeasured=m.UNMEASURED,junction_interpretation='hypothesis only')
    assembly=dict(status='no_contigs',candidate_reads=count,candidate_templates=count,contig_count=0,
        reason=None,candidate_policy='test',limitations='test',support={'mapped_records':0,'proper_pair_records':0})
    (path/'assembly.contigs.fasta').touch(); (path/'assembly.paf').touch()
    m.write_tsv(path/'assembly-contigs.tsv',
        ['contig','length','longest_stop_free_orf_aa','exact_terminal_inverted_repeat_bp'],[])
    return refs,metadata,metrics,contamination,assembly


def check_semantic_fixture(path, count=1, corruption=None):
    m=module(); refs,metadata,metrics,contamination,assembly=semantic_fixture(path,count,corruption)
    old_sha,old_assets=m.sha,m.validate_assets
    m.sha=lambda _: 'locked'
    m.validate_assets=lambda *_: (refs,metadata,{})
    try:
        return m.validate_semantics(path,{'asset_lock_sha256':'locked','row':{'preset':'sr'}},
            {'observed_layout':'SE'},metrics,contamination,assembly,{'target':400},path)
    finally:
        m.sha,m.validate_assets=old_sha,old_assets


def test_semantic_validation_is_bounded_under_large_template_table(tmp_path):
    """Reproduce plasma's list(reader) failure under an explicit address-space cap."""
    import subprocess
    import sys
    source=Path(__file__).resolve()
    code='''import importlib.util,resource,sys
from pathlib import Path
spec=importlib.util.spec_from_file_location('fixture',sys.argv[1])
fixture=importlib.util.module_from_spec(spec); spec.loader.exec_module(fixture)
resource.setrlimit(resource.RLIMIT_AS,(256*1024*1024,256*1024*1024))
fixture.check_semantic_fixture(Path(sys.argv[2]),400000)
'''
    result=subprocess.run([sys.executable,'-c',code,str(source),str(tmp_path)],capture_output=True,text=True)
    assert result.returncode == 0, result.stdout+result.stderr


def test_streaming_semantics_preserves_late_corruption_checks(tmp_path):
    import pytest
    for corruption,message in [('duplicate_name','duplicate or missing template'),
                               ('representative','duplicate representative'),('width','invalid row width')]:
        path=tmp_path/corruption; path.mkdir()
        with pytest.raises(ValueError,match=message):
            check_semantic_fixture(path,17,corruption)


def test_streaming_insert_median_preserves_integer_range(tmp_path):
    check_semantic_fixture(tmp_path,3,'large_insert')


def test_validation_scratch_is_removed_after_success_and_late_failure(tmp_path,monkeypatch):
    import pytest
    scratch=tmp_path/'execute'; scratch.mkdir()
    monkeypatch.setenv('_CONDOR_SCRATCH_DIR',str(scratch))
    success=tmp_path/'success'; success.mkdir()
    check_semantic_fixture(success,3)
    assert list(scratch.iterdir()) == []
    failure=tmp_path/'failure'; failure.mkdir()
    with pytest.raises(ValueError,match='duplicate or missing template'):
        check_semantic_fixture(failure,3,'duplicate_name')
    assert list(scratch.iterdir()) == []


def test_recover_complete_transaction_preserves_producer_and_restart_safety(tmp_path,monkeypatch):
    import hashlib
    import pytest
    m=module(); stage=tmp_path/'stage'; stage.mkdir(); assets=tmp_path/'assets'; assets.mkdir()
    transaction=stage/('.SRR1.txn.'+'a'*32); transaction.mkdir()
    manifest=tmp_path/'manifest.tsv'; manifest.write_text('run_accession\tpreset\nSRR1\tsr\n')
    producer=tmp_path/'frozen-v2.py'; producer.write_text('frozen producer\n')
    lock=tmp_path/'lock.json'; lock.write_text('locked\n')
    (assets/'assets.json').write_text('{}\n')
    method=dict(row={'run_accession':'SRR1','preset':'sr'},worker_sha256=m.sha(producer),
        asset_lock_sha256=m.sha(lock),assets_manifest_sha256=m.sha(assets/'assets.json'),method_version='old-producer-v2')
    status={'fingerprint':hashlib.sha256(m.encoded(method)).hexdigest(),'status':'success','exit_code':0}
    m.write_json(transaction/'method.json',method); m.write_json(transaction/'status.json',status)
    original={p.name:p.read_bytes() for p in transaction.iterdir()}
    monkeypatch.setattr(m,'validate_assets',lambda *_: ({},{},{}))
    def validate(path,run,fingerprint,*_):
        assert run == 'SRR1' and fingerprint == status['fingerprint']
        return json.loads((path/'status.json').read_text())
    monkeypatch.setattr(m,'validate_result',validate)
    args=dict(transaction=transaction,stage_root=stage,run='SRR1',fingerprint=status['fingerprint'],
        producer_worker=producer,manifest=manifest,lock=lock,assets=assets)
    with pytest.raises(ValueError,match='identity'):
        m.recover_transaction(**(args|{'producer_worker':lock}))
    assert transaction.exists() and not (stage/'SRR1').exists()
    assert m.recover_transaction(**args) == 0
    assert not transaction.exists()
    assert {p.name:p.read_bytes() for p in (stage/'SRR1').iterdir()} == original
    assert m.recover_transaction(**args) == 0
    assert {p.name:p.read_bytes() for p in (stage/'SRR1').iterdir()} == original
    other=stage/('.SRR1.txn.'+'b'*32); other.mkdir()
    with pytest.raises(ValueError,match='already exists'):
        m.recover_transaction(**(args|{'transaction':other}))
    assert other.exists()
    separate=tmp_path/'separate'; separate.mkdir()
    candidate=separate/transaction.name; candidate.mkdir()
    (separate/'SRR1').symlink_to(separate/'missing')
    with pytest.raises(ValueError,match='symlink'):
        m.recover_transaction(**(args|{'transaction':candidate,'stage_root':separate}))
    assert candidate.exists() and (separate/'SRR1').is_symlink()
