"""Exercise scope freezing and fail-closed archive metadata validation."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts/build_strong_densovirus_manifests.py'
EXPECTED_SENTINELS = set('''
DRR812500 ERR13366412 SRR11392655 SRR11555834 SRR11556180 SRR11556263
SRR11556455 SRR11556509 SRR11556533 SRR11556555 SRR11556563 SRR11556627
SRR11556675 SRR11556839 SRR11556989 SRR12819130 SRR12819131 SRR13494437
SRR1754401 SRR1754442 SRR1754443 SRR1754446 SRR1754482 SRR1754483 SRR1754485
SRR1754486 SRR1754487 SRR1754489 SRR1754495 SRR1754501 SRR1754507 SRR1754513
SRR1754519 SRR1754631 SRR1754632 SRR1754639 SRR1754640 SRR1754646 SRR1754650
SRR1754708 SRR22334635 SRR22334884 SRR22334885 SRR22334886 SRR22753756
SRR24010792 SRR24793411 SRR25288724 SRR26324927 SRR27876286
SRR28128555 SRR28128562 SRR28128563 SRR28128566 SRR28128567 SRR28128570
SRR28128571 SRR28128572 SRR28128581 SRR28128582 SRR28128583 SRR28128601
SRR28128602 SRR28128609 SRR28128610 SRR28128611 SRR28128613 SRR28128614
SRR28128615 SRR28128619 SRR28128636 SRR28128637 SRR28128655 SRR28128657
SRR28128658 SRR28128662 SRR28128666 SRR28128668 SRR28128669 SRR28128670
SRR28128672 SRR28128674 SRR28128679 SRR28128684 SRR28128689 SRR28128696
SRR28128704 SRR28572122 SRR29471118 SRR30615066 SRR30930627 SRR31402545
SRR31402546 SRR31402547 SRR31402548 SRR31402549 SRR31402550 SRR31502942
SRR31503039 SRR31503065 SRR31545000 SRR31545009 SRR31545081 SRR31545133
SRR31545423 SRR31545448 SRR31545523 SRR31545528 SRR31545533 SRR31545671
SRR31545718 SRR31545723 SRR31728490 SRR3581665 SRR3581666 SRR8478958
SRR12179528 ERR16024393 ERR13998652 SRR9150765 SRR12244187 SRR23442248
SRR28250982 SRR896107 SRR10917245
'''.split())


def module():
    assert SCRIPT.is_file(), 'missing fail-closed strong-densovirus manifest builder'
    spec = importlib.util.spec_from_file_location('strong_densovirus_manifests', SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def read_rows(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def archive_row(run='SRR1', sample='SAMN1', secondary='SRS1', project='PRJNA912732'):
    return dict(run_accession=run, study_accession=project, sample_accession=sample,
                secondary_sample_accession=secondary, experiment_accession='SRX'+run[3:],
                library_layout='PAIRED', read_count='10', base_count='1000',
                instrument_platform='ILLUMINA', fastq_bytes='100;200')


def test_exact_frozen_membership_and_complete_four_project_denominators(tmp_path):
    module().build_all(ROOT, tmp_path)
    sentinel = read_rows(tmp_path / 'manifests/strong-densovirus-sentinel.tsv')
    projects = read_rows(tmp_path / 'manifests/strong-densovirus-project-runs.tsv')
    assert {r['run_accession'] for r in sentinel} == EXPECTED_SENTINELS
    assert len(sentinel) == 125
    assert len(projects) == len({r['run_accession'] for r in projects}) == 3705
    assert {p: sum(r['bioproject'] == p for r in projects) for p in
            ('PRJNA1190437', 'PRJNA912732', 'PRJNA272507', 'PRJNA625732')} == {
                'PRJNA1190437': 1254, 'PRJNA912732': 160,
                'PRJNA272507': 477, 'PRJNA625732': 1814}
    assert sum(r['selection_scope'] == 'sentinel' for r in sentinel) == 83
    assert sum(r['selection_scope'] == 'project_context' for r in sentinel) == 42
    assert all(r['biosample'] and r['biosample_group'] == r['biosample'] for r in projects)
    assert all(int(r['cpus']) > 0 and int(r['memory_mb']) > 0 and int(r['disk_kib']) > 0
               for r in projects + sentinel)


def test_samples_are_grouped_without_collapsing_runs_or_source_circularity(tmp_path):
    module().build_all(ROOT, tmp_path)
    rows = {r['run_accession']: r for r in read_rows(tmp_path / 'manifests/strong-densovirus-sentinel.tsv')}
    assert rows['SRR12819130']['biosample_group'] == rows['SRR12819131']['biosample_group'] == 'SAMN16429808'
    assert rows['SRR1754708']['role'] == 'negative_control'
    assert rows['SRR1754708']['material'] == 'no-input control'
    assert rows['SRR8478958']['role'] == 'transcription_hypothesis'
    assert rows['SRR28128555']['role'] == 'shared_region_control'
    assert rows['SRR31402548']['source_reference_circularity'] == 'reference_source:OQ835745.1'
    assert rows['SRR31402545']['source_reference_circularity'] == 'different_donor_same_project:OQ835745.1'
    assert rows['SRR3581665']['source_reference_circularity'] == 'reference_source_project:NC_076998.1'
    assert rows['SRR3581666']['source_reference_circularity'] == 'reference_source_project:NC_076998.1'
    assert rows['SRR31502942']['selection_scope'] == 'project_context'


@pytest.mark.parametrize('rows, count, error', [
    ([archive_row()], 2, 'incomplete'),
    ([archive_row(), archive_row()], 2, 'duplicate'),
    ([archive_row(sample='', secondary='SRS1')], 1, 'BioSample'),
    ([archive_row(project='PRJNA000')], 1, 'project'),
    ([archive_row(), archive_row('SRR2', 'SAMN2', 'SRS1')], 2, 'identity'),
])
def test_project_validation_rejects_incomplete_or_ambiguous_identities(rows, count, error):
    with pytest.raises(ValueError, match=error):
        module().validate_project(rows, 'PRJNA912732', count)


def test_two_runs_from_one_biosample_are_not_duplicate_hosts():
    rows = [archive_row(), archive_row('SRR2')]
    result = module().validate_project(rows, 'PRJNA912732', 2)
    assert len(result) == 2
    assert {r['sample_accession'] for r in result} == {'SAMN1'}


def test_reversed_archive_order_and_rebuild_produce_identical_bytes(tmp_path):
    mod = module()
    first, second = tmp_path / 'first', tmp_path / 'second'
    mod.build_all(ROOT, first)
    mod.build_all(ROOT, second)
    for name in ('manifests/strong-densovirus-sentinel.tsv',
                 'manifests/strong-densovirus-project-runs.tsv',
                 'provenance/strong-densovirus-selection.json'):
        assert (first / name).read_bytes() == (second / name).read_bytes()
    rows = [archive_row('SRR2'), archive_row()]
    assert mod.validate_project(rows, 'PRJNA912732', 2) == mod.validate_project(rows[::-1], 'PRJNA912732', 2)


def test_cache_checksum_mismatch_fails_before_writing_any_outputs(tmp_path):
    copied = tmp_path / 'experiment'
    shutil.copytree(ROOT / 'inputs/strong-densovirus-metadata', copied / 'inputs/strong-densovirus-metadata')
    (copied / 'metadata').mkdir()
    shutil.copy(ROOT / 'metadata/ncbi-runinfo.tsv', copied / 'metadata/ncbi-runinfo.tsv')
    shutil.copy(ROOT / 'metadata/ncbi-biosample.tsv', copied / 'metadata/ncbi-biosample.tsv')
    output = tmp_path / 'output'
    source = copied / 'inputs/strong-densovirus-metadata/PRJNA912732-runs.tsv'
    source.write_text(source.read_text() + '\n')
    with pytest.raises(ValueError, match='checksum'):
        module().build_all(copied, output)
    assert not output.exists()


def test_missing_nominated_run_cannot_silently_shrink_selection():
    with pytest.raises(ValueError, match='missing selected run'):
        module().select_sentinels([])


def test_project_denominator_provenance_keeps_archive_totals_and_checksums(tmp_path):
    module().build_all(ROOT, tmp_path)
    provenance = json.loads((tmp_path / 'provenance/strong-densovirus-selection.json').read_text())
    assert provenance['project_denominators']['PRJNA272507']['run_count'] == 477
    assert provenance['project_denominators']['PRJNA272507']['negative_control_runs'] == ['SRR1754705', 'SRR1754706', 'SRR1754707', 'SRR1754708', 'SRR1754709']
    assert len(provenance['requests']) == 18
    assert all(r['requested_at_utc'] and len(r['sha256']) == 64 and r['url'].startswith('https://www.ebi.ac.uk/ena/portal/api/')
               for r in provenance['requests'])
    assert provenance['project_denominators']['PRJNA625732']['ena_count'] == 1814
    assert len(provenance['outputs']) == 2


@pytest.mark.parametrize('field,value,error', [('library_layout', '', 'layout'),
                                                ('read_count', '0', 'read_count'),
                                                ('base_count', 'oops', 'base_count')])
def test_invalid_archive_resource_metadata_is_not_silently_accepted(field, value, error):
    row = archive_row()
    row[field] = value
    with pytest.raises(ValueError, match=error):
        module().validate_project([row], 'PRJNA912732', 1)


def test_missing_ena_descriptions_retain_cached_ncbi_host_and_sample_labels(tmp_path):
    module().build_all(ROOT, tmp_path)
    rows = {r['run_accession']: r for r in read_rows(tmp_path / 'manifests/strong-densovirus-sentinel.tsv')}
    assert rows['SRR27876286']['organism'] == 'Mus musculus'
    assert rows['SRR27876286']['sample_name'] == 'GSM8064158'


@pytest.mark.parametrize('same_biosample', [False, True])
def test_sample_aliases_are_consistent_across_cached_reports(tmp_path, same_biosample):
    copied = tmp_path / 'experiment'
    shutil.copytree(ROOT / 'inputs/strong-densovirus-metadata', copied / 'inputs/strong-densovirus-metadata')
    for directory in ('metadata', 'config'):
        (copied / directory).mkdir()
    for name in ('metadata/ncbi-runinfo.tsv', 'metadata/ncbi-biosample.tsv', 'config/workflow.toml'):
        shutil.copy(ROOT / name, copied / name)
    cache = copied / 'inputs/strong-densovirus-metadata'
    source = read_rows(cache / 'PRJNA1190437-runs.tsv')[0]
    target_path = cache / 'PRJNA912732-runs.tsv'
    target = read_rows(target_path)
    # Neither first report row is Logan-qualified, so only cross-report alias
    # validation can detect the conflicting identity before outputs are written.
    target[0]['secondary_sample_accession'] = source['secondary_sample_accession']
    if same_biosample:
        target[0]['sample_accession'] = source['sample_accession']
    with target_path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=target[0], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(target)
    receipt_path = target_path.with_suffix('.request.json')
    receipt = json.loads(receipt_path.read_text())
    receipt['sha256'] = hashlib.sha256(target_path.read_bytes()).hexdigest()
    receipt['bytes'] = target_path.stat().st_size
    receipt_path.write_text(json.dumps(receipt))
    output = tmp_path / 'output'
    if same_biosample:
        module().build_all(copied, output)
        assert (output / 'manifests/strong-densovirus-project-runs.tsv').is_file()
    else:
        with pytest.raises(ValueError, match='conflicting re-accessioned sample identity'):
            module().build_all(copied, output)
        assert not output.exists()


def test_breadth_audit_addendum_exact_membership_roles_and_material(tmp_path):
    module().build_all(ROOT, tmp_path)
    selected = read_rows(tmp_path / 'manifests/strong-densovirus-sentinel.tsv')
    addendum = {r['run_accession']: r for r in selected if 'breadth-audit-addendum' in r['metadata_source']}
    assert set(addendum) == {'SRR12179528', 'ERR16024393', 'ERR13998652', 'SRR9150765',
                             'SRR12244187', 'SRR23442248', 'SRR28250982', 'SRR896107', 'SRR10917245'}
    assert {run: r['role'] for run, r in addendum.items()} == {
        'SRR12179528': 'primary_mammal_candidate',
        'ERR16024393': 'cross_host_comparator',
        'ERR13998652': 'cross_host_comparator',
        'SRR9150765': 'assay_control',
        'SRR12244187': 'mammal_candidate',
        'SRR23442248': 'assay_control',
        'SRR28250982': 'mammal_candidate',
        'SRR896107': 'assay_control',
        'SRR10917245': 'source_reference_control',
    }
    assert all(r['selection_scope'] == 'sentinel' for r in addendum.values())
    assert 'SRR23442249' not in {r['run_accession'] for r in selected}
    assert {run: r['material'] for run, r in addendum.items()} == {
        'SRR12179528': 'feces metagenome; host: Chiroptera',
        'ERR16024393': 'Caecum; host: Meleagris gallopavo',
        'ERR13998652': 'feces metagenome; host: Podarcis muralis',
        'SRR9150765': 'C57BL/6J Male P56 Mouse Brain',
        'SRR12244187': 'hematopoietic endothelia cells',
        'SRR23442248': 'whole blood; whole blood depleted of red blood cells',
        'SRR28250982': 'BAT1462-Single feces; host: Chaerephon leucogaster',
        'SRR896107': 'IMR90 cells',
        'SRR10917245': 'plasma 14; host: Homo sapiens',
    }
    assert addendum['SRR10917245']['source_reference_circularity'] == 'reference_source:MN968058.1'
    assert addendum['SRR23442248']['library_strategy'] == 'Bisulfite-Seq'
    assert addendum['SRR896107']['library_strategy'] == 'ChIP-Seq'


def test_breadth_audit_provenance_separates_core_from_reference_source(tmp_path):
    module().build_all(ROOT, tmp_path)
    provenance = json.loads((tmp_path / 'provenance/strong-densovirus-selection.json').read_text())
    addendum = provenance.get('breadth_audit_addendum', {})
    assert set(addendum.get('core_run_accessions', [])) == {
        'SRR12179528', 'ERR16024393', 'ERR13998652', 'SRR9150765',
        'SRR12244187', 'SRR23442248', 'SRR28250982', 'SRR896107'}
    assert addendum['source_reference_control_run_accessions'] == ['SRR10917245']
    assert addendum['excluded_run_accessions'] == ['SRR23442249']
    assert addendum['metadata_details']['SRR12179528']['host_scientific_name'] == 'Chiroptera'
    assert addendum['metadata_details']['SRR12179528']['host_tax_id'] == '9397'
    assert addendum['metadata_details']['SRR28250982']['host'] == 'Chaerephon leucogaster'
    assert 'Feline' in addendum['host_metadata_discrepancy']
