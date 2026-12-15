#!/usr/bin/env python3
"""Freeze strong-densovirus scopes from checksum-verified cached archive metadata.

Run offline with the experiment's pixi Python. ENA responses and request receipts
are retained under inputs/strong-densovirus-metadata; no read data are fetched.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re

from densovirus_sra.config import load_config
from densovirus_sra.manifest import calculate_resources, choose_preset

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROJECTS = ('PRJNA1190437', 'PRJNA912732', 'PRJNA272507', 'PRJNA625732')
CONTROL_PROJECTS = ('PRJNA1081457', 'PRJNA1188190', 'PRJNA322666')
COHORTS = PROJECTS + CONTROL_PROJECTS
# The qualified universe is frozen by the existing NCBI metadata file, not by
# whether a run is present in the new complete project report.
NOMINATED = set('''SRR22753756 SRR31545448 SRR31503065 SRR31545523 SRR11392655
SRR8478958 SRR12819130 SRR12819131 DRR812500 SRR11556555 SRR24793411 SRR27876286
SRR1754483 SRR1754639 SRR1754708 SRR13494437 SRR28572122 SRR26324927
SRR22334635 SRR22334884 SRR22334885 SRR22334886 SRR31728490 SRR29471118
SRR24010792 ERR13366412 SRR30615066 SRR30930627 SRR25288724'''.split())
ADDENDUM_CORE = set('''SRR12179528 ERR16024393 ERR13998652 SRR9150765
SRR12244187 SRR23442248 SRR28250982 SRR896107'''.split())
ADDENDUM_SOURCE_CONTROLS = {'SRR10917245'}
NOMINATED |= ADDENDUM_CORE | ADDENDUM_SOURCE_CONTROLS
ADDENDUM_ROLES = {
    'SRR12179528': ('primary_mammal_candidate', 'bat-order fecal virome; primary nonhuman mammal association candidate', 'not_known_reference_source'),
    'ERR16024393': ('cross_host_comparator', 'turkey caecum cross-host comparator', 'not_known_reference_source'),
    'ERR13998652': ('cross_host_comparator', 'common wall lizard feces cross-host comparator', 'not_known_reference_source'),
    'SRR9150765': ('assay_control', 'mouse brain single-nucleus methylome assay control', 'not_known_reference_source'),
    'SRR12244187': ('mammal_candidate', 'mouse hematopoietic endothelial RNA candidate', 'not_known_reference_source'),
    'SRR23442248': ('assay_control', 'mouse whole-blood scBS-seq assay control; exclude SRR23442249', 'not_known_reference_source'),
    'SRR28250982': ('mammal_candidate', 'divergent bat metatranscriptome candidate', 'not_known_reference_source'),
    'SRR896107': ('assay_control', 'human IMR90 ChIP/cell-culture assay control', 'not_known_reference_source'),
    'SRR10917245': ('source_reference_control', 'MN968058.1 source/reference control; not independent mammal confirmation', 'reference_source:MN968058.1'),
}
RUN_ROLES = {
    'SRR11392655': ('primary human TH1 cells', 'primary_human_candidate', 'primary TH1 mechanistic candidate'),
    'SRR8478958': ('CSF lymphocytes', 'transcription_hypothesis', 'narrow NS3 RNA signal; test transcription rather than whole-genome breadth'),
    'SRR12819130': ('OCI-AML3 cell line', 'cell_line_candidate', 'OCI-AML3 reproducible PQ335166 signal; one BioSample with SRR12819131'),
    'SRR12819131': ('OCI-AML3 cell line', 'cell_line_candidate', 'OCI-AML3 reproducible PQ335166 signal; one BioSample with SRR12819130'),
    'DRR812500': ('mouse whole blood', 'primary_mammal_candidate', 'primary mouse whole-blood candidate'),
    'SRR24793411': ('mouse sperm', 'mammal_candidate', 'mouse sperm host-association candidate'),
    'SRR27876286': ('mouse ganglionic eminence', 'mammal_candidate', 'mouse ganglionic eminence candidate'),
    'SRR13494437': ('bat metagenome', 'mammal_candidate', 'broad bat PQ335166 signal'),
    'SRR28572122': ('spider pooled silk glands', 'arthropod_control', 'full PQ335166 breadth in spider silk glands'),
    'SRR26324927': ('ant metagenome', 'arthropod_control', 'full OQ835745 breadth in ant metagenome'),
    'SRR31728490': ('Stegodyphus spider', 'partial_breadth_control', 'largest narrow Stegodyphus pileup; high count does not imply breadth'),
    'SRR29471118': ('Stegodyphus spider', 'partial_breadth_control', 'stronger approximately 962-bp Stegodyphus candidate'),
    'SRR24010792': ('air metagenome', 'environmental_control', 'air full-genome comparator'),
    'ERR13366412': ('dust metagenome', 'environmental_control', 'dust full-genome comparator'),
    'SRR30615066': ('air metagenome', 'environmental_control', 'air full-genome comparator'),
    'SRR30930627': ('cassava', 'discordant_host_control', 'technically strong NC_076998 signal in biologically discordant cassava'),
    'SRR25288724': ('bat metagenome', 'partial_breadth_control', 'high-count narrow-breadth bat control'),
}
FIELDS = '''run_accession biosample biosample_group bioproject experiment_accession
archive_sample_alias sample_name sample_title organism material material_source role
selection_scope selection_rationale source_reference_circularity logan_qualified
library_name library_strategy library_source library_selection layout platform instrument
read_count bases expected_bytes resource_size_source cpus memory_mb disk_kib resource_flag
preset preset_flag metadata_source'''.split()


def tsv_rows(text: str) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(text), delimiter='\t'))


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def biosample_id(row: dict[str, str]) -> str:
    candidates = {token for key in ('sample_accession', 'secondary_sample_accession')
                  for token in re.split(r'[;,]', row.get(key, '')) if token.startswith('SAM')}
    if len(candidates) != 1:
        raise ValueError(f"missing or ambiguous BioSample identity: {row.get('run_accession')}")
    return candidates.pop()


def validate_project(rows: list[dict[str, str]], project: str,
                     expected_count: int) -> list[dict[str, str]]:
    """Reject truncation, duplicate accessions, identity conflicts and bad resources."""
    seen: set[str] = set()
    aliases: dict[str, str] = {}
    for row in rows:
        run = row.get('run_accession', '')
        if not re.fullmatch(r'[SED]RR\d+', run):
            raise ValueError(f'invalid run accession: {run}')
        if run in seen:
            raise ValueError(f'duplicate run accession: {run}')
        seen.add(run)
        if project and project not in (row.get('study_accession'), row.get('secondary_study_accession')):
            raise ValueError(f'wrong project for {run}: expected {project}')
        sample = biosample_id(row)
        for key in ('sample_accession', 'secondary_sample_accession'):
            for alias in re.split(r'[;,]', row.get(key, '')):
                if alias and aliases.setdefault(alias, sample) != sample:
                    raise ValueError(f'conflicting re-accessioned sample identity: {alias}')
        if row.get('library_layout') not in ('SINGLE', 'PAIRED'):
            raise ValueError(f'unknown library layout: {run}')
        for field in ('read_count', 'base_count'):
            try:
                valid = int(row.get(field, '')) > 0
            except ValueError:
                valid = False
            if not valid:
                raise ValueError(f'invalid {field}: {run}')
    if expected_count <= 0 or len(rows) != expected_count:
        raise ValueError(f'incomplete project {project}: {len(rows)} rows; ENA count {expected_count}')
    return sorted(rows, key=lambda r: r['run_accession'])


def select_sentinels(existing: list[dict[str, str]]) -> list[dict[str, str]]:
    """Keep all qualified cohort members and the nominated cross-project sentinels."""
    selected = [row for row in existing if row['bioproject'] in COHORTS
                or row['run_accession'] in NOMINATED]
    seen = {row['run_accession'] for row in selected}
    if len(seen) != len(selected):
        raise ValueError('duplicate selected run')
    missing = NOMINATED - seen
    if missing:
        raise ValueError('missing selected run: ' + ','.join(sorted(missing)))
    if {row['bioproject'] for row in selected} & set(COHORTS) != set(COHORTS):
        raise ValueError('missing selected run cohort')
    return sorted(selected, key=lambda r: r['run_accession'])


def load_cache(root: Path):
    """Verify every raw response against its retained request receipt before parsing."""
    cache = root / 'inputs/strong-densovirus-metadata'
    all_rows, requests, totals = {}, [], {}
    for scope in (*COHORTS, 'individual-sentinels', 'breadth-audit-addendum'):
        contents = {}
        for endpoint, suffix in (('search', 'runs'), ('count', 'count')):
            path = cache / f'{scope}-{suffix}.tsv'
            receipt = json.loads(path.with_suffix('.request.json').read_text())
            data = path.read_bytes()
            if receipt['sha256'] != sha256(data) or receipt['bytes'] != len(data):
                raise ValueError(f'cache checksum mismatch: {path.name}')
            if (receipt['scope'] != scope or receipt['endpoint'] != endpoint
                    or receipt['path'] != path.relative_to(root).as_posix()
                    or not receipt['requested_at_utc']
                    or not receipt['url'].startswith('https://www.ebi.ac.uk/ena/portal/api/' + endpoint + '?')):
                raise ValueError(f'invalid cache request receipt: {path.name}')
            requests.append(receipt)
            contents[endpoint] = data.decode('utf-8')
        count_rows = tsv_rows(contents['count'])
        if len(count_rows) != 1 or set(count_rows[0]) != {'count'}:
            raise ValueError(f'invalid ENA count response: {scope}')
        totals[scope] = int(count_rows[0]['count'])
        all_rows[scope] = validate_project(tsv_rows(contents['search']),
                                          scope if scope in COHORTS else '', totals[scope])
    # Archive sample aliases identify BioSamples across projects as well as
    # within reports; per-project validation cannot catch conflicting scopes.
    combined = [row for rows in all_rows.values() for row in rows]
    validate_project(combined, '', len(combined))
    return all_rows, sorted(requests, key=lambda r: r['path']), totals


def classify(row: dict[str, str]):
    """Retain explicit negative controls and reference-source circularity."""
    run, project = row['run_accession'], row['study_accession']
    context = (row.get('sample_title', '') + ' ' + row.get('sample_alias', '')).lower()
    circularity = 'not_known_reference_source'
    if run in ADDENDUM_ROLES:
        role, rationale, circularity = ADDENDUM_ROLES[run]
        return (row.get('scientific_name', ''), role,
                'Task 1 breadth audit addendum; ' + rationale, circularity)
    if any(token in context for token in ('negative_control', 'negative control', 'no-input', 'no_input', 'blank')):
        return ('no-input control' if run == 'SRR1754708' else 'metadata-labelled negative control',
                'negative_control', 'explicit project negative control; test carryover and index hopping', circularity)
    if project == 'PRJNA1081457':
        return ('plasma extracellular vesicles', 'shared_region_control',
                'qualified shared-region cohort; signals are not presumed infections', circularity)
    if project == 'PRJNA1188190':
        alias = row.get('sample_alias')
        if alias == 'U172329':
            return ('human plasma', 'reference_source_control', 'U172329 reference-source provenance control',
                    'reference_source:OQ835745.1')
        if alias == 'U172471':
            return ('human plasma', 'second_donor_candidate', 'U172471 informative second donor; retain same-project provenance',
                    'different_donor_same_project:OQ835745.1')
        raise ValueError(f'unresolved PRJNA1188190 donor: {run}')
    if project == 'PRJNA322666':
        return ('human CSF', 'reference_source_control', 'original HuCSF-DV1 source-linked CSF controls',
                'reference_source_project:NC_076998.1')
    if run in RUN_ROLES:
        return (*RUN_ROLES[run], circularity)
    if project == 'PRJNA900057':
        return ('Dorylus whole insect', 'partial_breadth_control',
                'all four qualified Dorylus runs; three Illumina plus ONT test within-project recurrence', circularity)
    cohort = {
        'PRJNA1190437': ('human breast tissue', 'primary_human_candidate', 'breast-tissue cohort; compare every project run and control'),
        'PRJNA912732': ('human plasma', 'primary_human_candidate', 'modern human plasma; compare every project run'),
        'PRJNA272507': ('mouse ES cells', 'mammal_candidate', 'mouse ES-cell cohort; compare no-input controls'),
        'PRJNA625732': ('mouse neuronal material', 'mammal_candidate', 'neuronal cohort; compare every project run'),
    }
    if project not in cohort:
        raise ValueError(f'unclassified selection: {run}')
    return (*cohort[project], circularity)


def manifest_row(row, existing, biosamples, selected_scope, config, metadata_source):
    run, sample = row['run_accession'], biosample_id(row)
    old = existing.get(run, {})
    if old and (old['biosample'] != sample or old['bioproject'] != row['study_accession']):
        raise ValueError(f'NCBI/ENA identity disagreement: {run}')
    material, role, rationale, circularity = classify(row)
    if run in ADDENDUM_ROLES:
        details = dict.fromkeys(row[key] for key in ('tissue_type', 'cell_type', 'isolation_source', 'host_body_site') if row.get(key))
        material = ('; '.join(details) or biosamples.get(sample, {}).get('source_name')
                    or old.get('source_name') or material)
        host = row.get('host_scientific_name') or row.get('host')
        if host:
            material += '; host: ' + host
        material_source = 'ENA_sample_attributes_with_cached_NCBI_material_fallback'
    elif run in RUN_ROLES or row['study_accession'] in CONTROL_PROJECTS or role == 'negative_control' or row['study_accession'] == 'PRJNA900057':
        material_source = 'binding_spec_and_selection_ruling'
    else:
        material = (row.get('tissue_type') or row.get('cell_type') or row.get('isolation_source')
                    or biosamples.get(sample, {}).get('source_name') or material)
        material_source = 'ENA_sample_attributes_or_project_context'
    sizes = {}
    for key in ('fastq_bytes', 'sra_bytes'):
        if row.get(key):
            try:
                sizes[key] = sum(int(token) for token in row[key].split(';'))
            except ValueError as exc:
                raise ValueError(f'invalid {key}: {run}') from exc
    if old.get('reported_bytes'):
        sizes['cached_ncbi_sra_bytes'] = int(old['reported_bytes'])
    size_source = max(sizes, key=lambda k: sizes[k]) if sizes else 'size_fallback'
    size = sizes.get(size_source, 0)
    request = calculate_resources(size, row.get('instrument_platform', ''), config.resources)
    average = int(row['base_count']) / int(row['read_count'])
    # ENA's read_count may denote spots for paired libraries. Platform takes
    # precedence in the existing preset chooser; no host denominator is inferred.
    preset = choose_preset(row.get('instrument_platform', ''), row.get('instrument_model', ''),
                           row.get('library_strategy', ''), average)
    if selected_scope == 'project_context':
        rationale = 'Logan-qualified project context; ' + rationale
    elif selected_scope == 'project_denominator':
        rationale = 'complete public ENA project run denominator; ' + rationale
    return dict(zip(FIELDS, (
        run, sample, sample, row['study_accession'], row.get('experiment_accession', ''),
        row.get('secondary_sample_accession', ''), row.get('sample_alias') or old.get('sample_name', ''), row.get('sample_title', ''),
        row.get('scientific_name') or old.get('organism', ''), material, material_source, role, selected_scope, rationale,
        circularity, 'true' if old else 'false', row.get('library_name', ''), row.get('library_strategy', ''),
        row.get('library_source', ''), row.get('library_selection', ''),
        {'SINGLE': 'SE', 'PAIRED': 'PE'}[row['library_layout']], row.get('instrument_platform', ''),
        row.get('instrument_model', ''), row['read_count'], row['base_count'], size, size_source,
        request.cpus, request.memory_gb * 1024, request.disk_kib, request.flag, preset.preset,
        preset.flag, metadata_source,
    ), strict=True))


def render_tsv(rows):
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(sorted(rows, key=lambda r: r['run_accession']))
    return buffer.getvalue().encode()


def build_all(root: Path, output: Path) -> dict:
    """Validate all inputs before writing either manifest or the final provenance."""
    cache, requests, totals = load_cache(root)
    ncbi_path = root / 'metadata/ncbi-runinfo.tsv'
    old_rows = tsv_rows(ncbi_path.read_text())
    existing = {r['run_accession']: r for r in old_rows}
    if len(existing) != len(old_rows):
        raise ValueError('duplicate cached NCBI run accession')
    selected = select_sentinels(old_rows)
    sample_path = root / 'metadata/ncbi-biosample.tsv'
    biosamples = {r['accession']: r for r in tsv_rows(sample_path.read_text())}
    config_path = root / 'config/workflow.toml'
    config = load_config(config_path)
    authoritative, sources = {}, {}
    for scope, rows in cache.items():
        for row in rows:
            run = row['run_accession']
            if run in authoritative:
                raise ValueError(f'duplicate run across archive requests: {run}')
            authoritative[run] = row
            sources[run] = f'inputs/strong-densovirus-metadata/{scope}-runs.tsv'
    sentinel = []
    for old in selected:
        run = old['run_accession']
        if run not in authoritative:
            raise ValueError(f'missing selected run in authoritative cache: {run}')
        scope = 'sentinel' if run in NOMINATED or old['bioproject'] in CONTROL_PROJECTS else 'project_context'
        sentinel.append(manifest_row(authoritative[run], existing, biosamples, scope, config, sources[run]))
    projects = [manifest_row(row, existing, biosamples, 'project_denominator', config, sources[row['run_accession']])
                for project in PROJECTS for row in cache[project]]
    outputs = {
        'manifests/strong-densovirus-sentinel.tsv': render_tsv(sentinel),
        'manifests/strong-densovirus-project-runs.tsv': render_tsv(projects),
    }
    provenance = {
        'schema_version': 1,
        'purpose': 'bounded strong-densovirus sentinel selection and complete public project denominators',
        'scope_date': max(r['requested_at_utc'] for r in requests),
        'denominator_definition': 'All public ENA read_run records at the recorded request time; report row count must match a separate ENA /count query. These are run/BioSample denominators, not independent host counts; unavailable or private runs cannot be enumerated.',
        'selection_ruling': {
            'cohorts': 'freeze every Logan-qualified run in named cohorts; nominated leads and control cohorts are sentinel; remaining qualified cohort members are project_context',
            'Dorylus': 'all four PRJNA900057 qualified runs (three Illumina plus SRR22334635 ONT) because within-project recurrence is the control',
            'Stegodyphus': 'SRR31728490 (largest narrow pileup) and SRR29471118 (stronger ~962-bp candidate); exclude SRR30733539 from this bounded sentinel panel',
            'breadth_audit_addendum': 'Add eight core candidates/comparators after Task 1 breadth audit, plus SRR10917245 separately as MN968058.1 source/reference control; do not add SRR23442249.',
        },
        'breadth_audit_addendum': {
            'core_run_accessions': sorted(ADDENDUM_CORE),
            'source_reference_control_run_accessions': sorted(ADDENDUM_SOURCE_CONTROLS),
            'excluded_run_accessions': ['SRR23442249'],
            'host_metadata_discrepancy': 'For SRR12179528 / SAMN15468906, authoritative sample-level ENA host is Chiroptera (taxon 9397). The parent breadth audit reported BioProject PRJNA565775 relevance_other=Feline; this is conflicting/coarse project metadata, not the sample host. Preserve the bat-order fecal virome interpretation.',
            'metadata_details': {run: {
                **{key: authoritative[run].get(key, '') for key in (
                    'sample_accession', 'sample_alias', 'sample_title', 'scientific_name',
                    'host', 'host_scientific_name', 'host_tax_id', 'tissue_type',
                    'cell_type', 'isolation_source', 'host_body_site', 'library_strategy')},
                'material': next(r['material'] for r in sentinel if r['run_accession'] == run),
                'role': ADDENDUM_ROLES[run][0],
                'metadata_source': sources[run],
            } for run in sorted(ADDENDUM_CORE | ADDENDUM_SOURCE_CONTROLS)},
        },
        'sentinel_scope': {'total_runs': len(sentinel), 'biosamples': len({r['biosample'] for r in sentinel}),
                           'sentinel_runs': sum(r['selection_scope'] == 'sentinel' for r in sentinel),
                           'project_context_runs': sum(r['selection_scope'] == 'project_context' for r in sentinel),
                           'run_accessions': sorted(r['run_accession'] for r in sentinel)},
        'project_denominators': {p: {
            'run_count': len(cache[p]), 'ena_count': totals[p],
            'biosample_count': len({biosample_id(r) for r in cache[p]}),
            'logan_qualified_runs': sum(r['run_accession'] in existing for r in cache[p]),
            'negative_control_runs': sorted(r['run_accession'] for r in projects if r['bioproject'] == p and r['role'] == 'negative_control'),
            'control_annotation_limit': 'Explicit negative-control labels only; absence of such labels does not establish absence of experimental controls.',
        } for p in PROJECTS},
        'source_circularity_basis': 'Binding design: U172329 is OQ835745 reference-source donor, U172471 is a different donor in the same project; PRJNA322666 is the original HuCSF-DV1 source-linked project. The Task 1 breadth-audit ruling adds SRR10917245 separately as MN968058.1 source/reference control. ENA confirms run/donor/BioSample linkage, not reference independence.',
        'descriptive_fallback_policy': 'Missing ENA sample aliases and organism labels fall back to the checksum-recorded cached NCBI RunInfo; identities must agree before any fallback.',
        'identity_policy': 'One row per unique run; BioSample IDs group repeated runs; archive sample aliases must map to one BioSample. Multiple BioSamples may still belong to the same host.',
        'resource_policy': 'Existing config/workflow.toml resource calculator, using the maximum reported compressed FASTQ/SRA bytes or explicit size fallback. Requests are planning values for later competitive mapping; no reads fetched.',
        'requests': requests,
        'local_inputs': [{'path': p.relative_to(root).as_posix(), 'sha256': sha256(p.read_bytes())}
                         for p in (ncbi_path, sample_path, config_path)],
        'outputs': [{'path': path, 'sha256': sha256(data), 'bytes': len(data)}
                    for path, data in sorted(outputs.items())],
    }
    outputs['provenance/strong-densovirus-selection.json'] = (json.dumps(provenance, indent=2, sort_keys=True) + '\n').encode()
    for name, data in outputs.items():
        path = output / name
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(path.suffix + '.tmp')
        temporary.write_bytes(data)
        temporary.replace(path)
    return provenance


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=PROJECT_ROOT)
    parser.add_argument('--output-root', type=Path)
    args = parser.parse_args()
    try:
        provenance = build_all(args.root, args.output_root or args.root)
    except (ValueError, OSError, KeyError) as exc:
        parser.exit(1, f'manifest freeze refused: {exc}\n')
    print(f"sentinel scope: {provenance['sentinel_scope']['total_runs']} runs")
    for project, counts in provenance['project_denominators'].items():
        print(f"{project}: {counts['run_count']} runs; ENA count {counts['ena_count']}; {counts['biosample_count']} BioSamples")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
