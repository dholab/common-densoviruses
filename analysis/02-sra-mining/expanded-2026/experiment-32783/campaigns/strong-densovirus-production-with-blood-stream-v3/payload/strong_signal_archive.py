"""Restart-safe bounded competitive remapping; no core-nt or whole-host inference.

All raw reads and intermediary alignments are execute-local. Published directories
contain checksummed mapped evidence and summaries and are committed by one rename.
"""
from __future__ import annotations

import argparse
import collections
import contextlib
import csv
import datetime
import fcntl
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import sqlite3
import statistics
import subprocess
import sys
import tempfile
import uuid

SCHEMA = 'strong-densovirus-result-v1'
METHOD_VERSION = 'strong-densovirus-stream-support-v3'
VALIDATOR_VERSION = 'strong-densovirus-bounded-validation-v2'
CIGAR = re.compile(r'(\d+)([MIDNSHP=X])')
VIRAL = {'focal', 'densovirus_competitor', 'arthropod_virus_competitor', 'endogenous_viral_element'}
SUCCESS_FILES = {'mapped.bam', 'mapped.bam.bai', 'metrics.json', 'templates.tsv',
                 'coverage.tsv', 'consensus.fasta', 'contamination.json',
                 'assembly.contigs.fasta', 'assembly.paf', 'assembly.json',
                 'assembly-contigs.tsv'}
BASE_FILES = {'status.json', 'method.json', 'commands.log'}
TEMPLATE_FIELDS = ['template','assignment','best_references','duplicate_of','fragment_sha256',
                   'proper_pair','insert_size','clipped','junction_hypothesis','input_read_count','alignments']
MARKER_DENOMINATOR = 'all input read records; best-AS marker role per mate, including ambiguous roles; roles can overlap'
UNMEASURED = ['total_mammalian_fraction','total_arthropod_fraction','dicistrovirus_fraction','environmental_fraction']
SCOPE = ('Bounded mitochondrial/viral/vector marker evidence, not total host fractions; '
         'no whole mammal/arthropod genome, full UniVec, environmental classifier or core-nt screen. '
         'Absence of these markers does not exclude contamination or establish infection.')


def require(value, message):
    if not value:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':')).encode()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, sort_keys=True, indent=2) + '\n')


def rc(sequence):
    return sequence.translate(str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN'))[::-1]


def fasta(path):
    name = None
    seq = []
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(seq).upper()
                name = line[1:].split()[0]
                seq = []
            else:
                require(name is not None, 'FASTA sequence without header')
                seq.append(line.strip())
    if name is not None:
        yield name, ''.join(seq).upper()


def fastq(path):
    with Path(path).open() as handle:
        while True:
            name = handle.readline()
            if not name:
                return
            sequence, plus, quality = handle.readline().strip(), handle.readline(), handle.readline().strip()
            require(name.startswith('@') and plus.startswith('+') and sequence and
                    len(sequence) == len(quality) and re.fullmatch('[ACGTNacgtn]+', sequence),
                    f'invalid or truncated FASTQ: {path}')
            yield re.sub(r'/[12]$', '', name[1:].split()[0]), sequence.upper(), quality


def write_tsv(path, fields, rows):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def sam_record(line):
    fields = line.rstrip('\n').split('\t')
    require(len(fields) >= 11, 'malformed SAM alignment')
    flag = int(fields[1])
    tags = dict(x.split(':', 2)[::2] for x in fields[11:] if x.count(':') >= 2)
    cigar = [(int(n), op) for n, op in CIGAR.findall(fields[5])]
    require(fields[5] == '*' or ''.join(f'{n}{op}' for n, op in cigar) == fields[5], 'invalid CIGAR')
    mapped = not flag & 4
    require(not mapped or 'AS' in tags, 'mapped alignment missing AS score')
    return dict(name=fields[0], flag=flag, reference=fields[2], start=int(fields[3])-1,
                mapq=int(fields[4]), cigar=fields[5], ops=cigar, insert=int(fields[8]),
                sequence=fields[9].upper(), quality=fields[10], score=int(tags.get('AS', 0)),
                mate=1 if flag & 64 else 2 if flag & 128 else 0, mapped=mapped)


def summarize_sam(lines, refs, metadata, output):
    """Consume queryname-sorted SAM, preserving every competitive mapping in TSV.

    Assignment: sum best AS per mate/reference; equal reference scores, low
    primary MAPQ, or incompatible best mate references imply ambiguity. The
    SQLite UNIQUE key covers all placements plus the canonical fragment hash.
    Reference depth/consensus use one primary placement per unique template only.
    """
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    database = sqlite3.connect(output / '.dedup.sqlite')
    database.execute('create table molecules (signature text primary key, template text)')
    depth = {name: {} for name in refs}
    metrics = dict(mapped_templates=0, unique_templates=0, ambiguous_templates=0,
                   deduplicated_templates=0, duplicate_templates=0, alignment_records=0,
                   secondary_alignments=0, supplementary_alignments=0,
                   primary_mapq20_records=0, proper_pair_templates=0,
                   junction_hypothesis_templates=0, clipped_templates=0,
                   viral_candidate_templates=0, deduplicated_viral_candidate_templates=0, assembly_candidate_reads=0)
    role_counts = collections.Counter()
    read_role_counts = collections.Counter()
    ambiguous_read_role_counts = collections.Counter()
    inserts = []
    template_fields = TEMPLATE_FIELDS
    handles = []
    try:
        table = (output/'templates.tsv').open('w', newline=''); handles.append(table)
        writer = csv.DictWriter(table, template_fields, delimiter='\t', lineterminator='\n'); writer.writeheader()
        names = (output/'.mapped-names').open('w'); handles.append(names)
        candidates = (output/'.candidate-names').open('w'); handles.append(candidates)
        records = (sam_record(line) for line in lines if line.strip() and not line.startswith('@'))
        for name, group in itertools.groupby(records, key=lambda r: r['name']):
            group = list(group)
            mapped = [r for r in group if r['mapped']]
            if not mapped:
                continue
            require(all(r['reference'] in refs for r in mapped), 'SAM reference absent from frozen panel')
            metrics['mapped_templates'] += 1
            names.write(name+'\n')
            metrics['alignment_records'] += len(mapped)
            metrics['secondary_alignments'] += sum(bool(r['flag'] & 256) for r in mapped)
            metrics['supplementary_alignments'] += sum(bool(r['flag'] & 2048) for r in mapped)
            primary = [r for r in mapped if not r['flag'] & (256 | 2048)]
            metrics['primary_mapq20_records'] += sum(r['mapq'] >= 20 for r in primary)
            scored = [r for r in mapped if not r['flag'] & 2048]
            by_mate = {}
            by_ref = {}
            for r in scored:
                by_mate.setdefault(r['mate'], {})[r['reference']] = max(
                    r['score'], by_mate.get(r['mate'], {}).get(r['reference'], -10**9))
            for mate, scores in by_mate.items():
                for ref, score in scores.items():
                    by_ref[ref] = by_ref.get(ref, 0) + score
            require(by_ref, 'mapped template has only supplementary alignments')
            best = sorted(r for r, score in by_ref.items() if score == max(by_ref.values()))
            mate_best = [set(r for r, score in scores.items() if score == max(scores.values()))
                         for scores in by_mate.values()]
            discordant = bool(mate_best) and not set.intersection(*mate_best)
            unique = len(best) == 1 and not discordant and bool(primary) and all(r['mapq'] >= 20 for r in primary)
            assignment = 'unique' if unique else 'ambiguous'
            metrics[assignment+'_templates'] += 1
            best_roles = {metadata[r]['role'] for r in set.union(*mate_best)}
            for mate, scores in by_mate.items():
                mate_refs = {r for r,score in scores.items() if score == max(scores.values())}
                roles = {metadata[r]['role'] for r in mate_refs}
                read_role_counts.update(roles)
                mate_primary = [r for r in primary if r['mate'] == mate]
                if len(mate_refs) > 1 or not mate_primary or any(r['mapq'] < 20 for r in mate_primary):
                    ambiguous_read_role_counts.update(roles)
            all_roles = {metadata[r['reference']]['role'] for r in mapped}
            junction = bool(any('vector' in role or role == 'adapter' for role in all_roles) and
                            any(role in VIRAL for role in all_roles))
            metrics['junction_hypothesis_templates'] += junction
            clipped = any(any(op in 'SH' for _, op in r['ops']) for r in primary)
            metrics['clipped_templates'] += clipped
            proper = any(r['flag'] & 2 for r in primary)
            metrics['proper_pair_templates'] += proper
            insert = max((abs(r['insert']) for r in primary), default=0)
            if insert:
                inserts.append(insert)
            seqs = {}
            for r in group:
                if not r['flag'] & (256 | 2048) and r['sequence'] != '*':
                    seqs[r['mate']] = rc(r['sequence']) if r['flag'] & 16 else r['sequence']
            require(seqs, 'template lacks primary sequence')
            # A whole fragment and its reverse orientation share one exact hash;
            # mates remain delimited, preventing concatenation collisions.
            ordered = [seqs[k] for k in sorted(seqs)]
            forward = '|'.join(ordered)
            reverse = '|'.join(rc(s) for s in reversed(ordered))
            fragment = hashlib.sha256(min(forward, reverse).encode()).hexdigest()
            placements = sorted((r['mate'],r['reference'],r['start'],r['cigar'],bool(r['flag'] & 16)) for r in mapped)
            signature = hashlib.sha256(encoded([fragment, placements])).hexdigest()
            previous = database.execute('select template from molecules where signature=?', (signature,)).fetchone()
            duplicate = previous[0] if previous else ''
            if duplicate:
                metrics['duplicate_templates'] += 1
            else:
                database.execute('insert into molecules values (?,?)', (signature, name))
                metrics['deduplicated_templates'] += 1
            for role in best_roles:
                role_counts[role] += 1
            viral = bool(all_roles & VIRAL)
            metrics['viral_candidate_templates'] += viral
            if viral and not duplicate:
                candidates.write(name+'\n')
                metrics['deduplicated_viral_candidate_templates'] += 1
                metrics['assembly_candidate_reads'] += len(seqs)
            if unique and not duplicate:
                # Overlapping mates contribute one best-quality base per template.
                calls = {}
                for r in primary:
                    if r['reference'] != best[0] or r['sequence'] == '*':
                        continue
                    pos, offset = r['start'], 0
                    for length, op in r['ops']:
                        if op in 'M=X':
                            for i in range(length):
                                p, q = pos+i, offset+i
                                if 0 <= p < len(refs[best[0]]) and q < len(r['sequence']):
                                    quality = ord(r['quality'][q])-33 if r['quality'] != '*' else 0
                                    key = (best[0], p)
                                    if quality >= 20 and r['sequence'][q] in 'ACGT' and quality > calls.get(key,(-1,''))[0]:
                                        calls[key] = (quality,r['sequence'][q])
                            pos += length; offset += length
                        elif op in 'IS': offset += length
                        elif op in 'DN': pos += length
                for (ref, pos), (_, base) in calls.items():
                    depth[ref].setdefault(pos, collections.Counter())[base] += 1
            alignments = [{k:r[k] for k in ('reference','start','cigar','mate','flag','mapq','score')} for r in mapped]
            writer.writerow(dict(template=name,assignment=assignment,best_references=json.dumps(best),
                duplicate_of=duplicate,fragment_sha256=fragment,proper_pair=int(proper),insert_size=insert,
                clipped=int(clipped),junction_hypothesis=int(junction),input_read_count=len(seqs),alignments=json.dumps(alignments,sort_keys=True)))
        metrics['proper_pair_fraction'] = metrics['proper_pair_templates']/metrics['mapped_templates'] if metrics['mapped_templates'] else 0
        metrics['median_insert_size'] = statistics.median(inserts) if inserts else None
        metrics['marker_template_counts'] = dict(role_counts)
        metrics['marker_read_counts'] = dict(read_role_counts)
        metrics['ambiguous_marker_read_counts'] = dict(ambiguous_read_role_counts)
        coverage = []
        with (output/'consensus.fasta').open('w') as consensus:
            for ref, sequence in refs.items():
                counts = depth[ref]
                depths = [sum(counts.get(i,{}).values()) for i in range(len(sequence))]
                assembled = []
                callable_positions = divergence = 0
                for pos in range(len(sequence)):
                    bases = counts.get(pos, {})
                    n = sum(bases.values())
                    base = max(bases, key=bases.get) if bases else 'N'
                    if n >= 3 and bases.get(base,0)/n >= .75:
                        callable_positions += 1
                        divergence += base != sequence[pos]
                        assembled.append(base)
                    else:
                        assembled.append('N')
                covered = [i for i,n in enumerate(depths) if n]
                intervals = []
                for _, block in itertools.groupby(enumerate(covered), lambda t:t[1]-t[0]):
                    block = list(block); intervals.append([block[0][1],block[-1][1]+1])
                coverage.append(dict(reference_id=ref,length=len(sequence),
                    breadth_1x=sum(n >= 1 for n in depths)/len(sequence),
                    breadth_3x=sum(n >= 3 for n in depths)/len(sequence),
                    breadth_10x=sum(n >= 10 for n in depths)/len(sequence),
                    mean_depth=sum(depths)/len(sequence),median_depth=statistics.median(depths),
                    callable_positions=callable_positions,divergent_positions=divergence,
                    divergence=divergence/callable_positions if callable_positions else '',
                    intervals_0based_halfopen=json.dumps(intervals)))
                if callable_positions:
                    consensus.write(f'>{ref}\n'+''.join(assembled)+'\n')
        write_tsv(output/'coverage.tsv', list(coverage[0]), coverage)
        write_json(output/'metrics.json', metrics)
        return metrics
    finally:
        for handle in handles:
            handle.close()
        database.close()
        (output/'.dedup.sqlite').unlink(missing_ok=True)


class Runtime:
    def __init__(self, assets, scratch, transaction, executable='apptainer'):
        self.assets, self.scratch, self.transaction = assets, scratch, transaction
        self.executable = executable
        (scratch/'tmp').mkdir(exist_ok=True)

    def command(self, args):
        command = [self.executable, 'exec', '--cleanenv', '--env', f'TMPDIR={self.scratch}/tmp']
        for directory in (self.assets, self.scratch, self.transaction):
            command += ['--bind', f'{directory.resolve()}:{directory.absolute()}']
        return command + [str(self.assets/'runtime.sif'), *map(str,args)]

    def run(self, args, stdout=None):
        with (self.transaction/'commands.log').open('a') as log:
            log.write(json.dumps(list(map(str,args)))+'\n'); log.flush()
            return subprocess.run(self.command(args), stdout=stdout or log, stderr=log, check=True,cwd=self.scratch)

    @contextlib.contextmanager
    def stream(self, args):
        """Consume tool output without a disk copy; never hide producer failure."""
        with (self.transaction/'commands.log').open('a') as log:
            log.write(json.dumps(list(map(str,args)))+'\n'); log.flush()
            process = subprocess.Popen(self.command(args), stdout=subprocess.PIPE,
                                       stderr=log, text=True, cwd=self.scratch,
                                       start_new_session=True)
            try:
                yield process.stdout
                process.stdout.close()
                code = process.wait()
                if code:
                    raise subprocess.CalledProcessError(code, process.args)
            except BaseException:
                try: os.killpg(process.pid,signal.SIGTERM)
                except ProcessLookupError: pass
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    try: os.killpg(process.pid,signal.SIGKILL)
                    except ProcessLookupError: pass
                    process.wait()
                raise
            finally:
                process.stdout.close()


def validate_assets(directory, lock_path):
    lock = json.loads(lock_path.read_text())
    manifest = json.loads((directory/'assets.json').read_text())
    require(manifest.get('schema') == 'strong-densovirus-assets-transaction-v1' and manifest.get('status') == 'validated', 'invalid asset transaction')
    require(manifest['lock_sha256'] == sha(lock_path) == sha(directory/'reference-lock.json'), 'asset lock differs from requested frozen lock')
    expected = {'competitive.fasta','competitive.fasta.fai','competitive.sr.mmi','runtime.sif','reference-lock.json','reference-metadata.tsv'}
    require(set(manifest['files']) == expected, 'incomplete asset inventory')
    for name in expected:
        path = directory/name
        require(path.is_file() and not path.is_symlink() and sha(path) == manifest['files'][name], f'asset checksum mismatch: {name}')
    require(sha(directory/'runtime.sif') == lock['runtime']['sha256'], 'runtime differs from frozen lock')
    require(sha(directory/'competitive.sr.mmi') == lock['expected_index_sha256'], 'index differs from frozen lock')
    require(sha(directory/'reference-metadata.tsv') == lock['metadata_sha256'], 'metadata differs from frozen lock')
    refs = dict(fasta(directory/'competitive.fasta'))
    require(len(refs) == len(lock['records']) and set(refs) == {r['reference_id'] for r in lock['records']}, 'reference inventory mismatch')
    for r in lock['records']:
        require(len(refs[r['reference_id']]) == r['length'] and hashlib.sha256(refs[r['reference_id']].encode()).hexdigest() == r['sequence_sha256'], 'reference sequence mismatch')
    with (directory/'reference-metadata.tsv').open() as handle:
        metadata = {r['reference_id']:r for r in csv.DictReader(handle,delimiter='\t')}
    require(set(metadata) == set(refs), 'metadata inventory mismatch')
    for r in lock['records']:
        require(metadata[r['reference_id']]['role'] == r['role'], 'reference role mismatch')
    return refs, metadata, manifest


def checksums(directory):
    with (directory/'checksums.sha256').open('w') as handle:
        for path in sorted(directory.iterdir()):
            if path.name != 'checksums.sha256':
                require(path.is_file() and not path.is_symlink(), 'nonregular result artifact')
                handle.write(f'{sha(path)}  {path.name}\n')
    for path in directory.iterdir():
        with path.open('rb') as handle:
            os.fsync(handle.fileno())
    fd = os.open(directory, os.O_RDONLY)
    try: os.fsync(fd)
    finally: os.close(fd)


def validate_result(directory, run=None, fingerprint=None, assets=None, executable='apptainer'):
    require(directory.is_dir() and not directory.is_symlink(), 'missing result directory')
    manifest = {}
    for line in (directory/'checksums.sha256').read_text().splitlines():
        match = re.fullmatch(r'([a-f0-9]{64})  ([A-Za-z0-9_.-]+)',line)
        require(match, 'invalid checksum manifest')
        digest, name = match.groups()
        require(name not in manifest and not name.startswith('.'), 'invalid or duplicate checksum name')
        manifest[name] = digest
    require(set(manifest) == {p.name for p in directory.iterdir()}-{'checksums.sha256'}, 'checksum inventory mismatch')
    for name, digest in manifest.items():
        path = directory/name
        require(path.is_file() and not path.is_symlink() and sha(path) == digest, f'result checksum mismatch: {name}')
    status = json.loads((directory/'status.json').read_text())
    require(status.get('schema') == SCHEMA and re.fullmatch('[DES]RR[0-9]+',status.get('run_accession','')), 'invalid status schema/run')
    require(run is None or run == status['run_accession'], 'wrong result run')
    require(fingerprint is None or fingerprint == status.get('fingerprint'), 'result method/input identity differs')
    require(re.fullmatch('[a-f0-9]{64}',status.get('fingerprint','')), 'missing result fingerprint')
    require(status.get('status') in {'success','no_hits','acquisition_failure','method_failure','interrupted'}, 'invalid result outcome')
    ok = status['status'] in {'success','no_hits'}
    require(status.get('retryable') is (status['status'] in {'acquisition_failure','interrupted'}), 'inconsistent retryability')
    require(status.get('exit_code') == (0 if ok else 10 if status['retryable'] else 20), 'inconsistent result exit code')
    expected = BASE_FILES | (SUCCESS_FILES if ok else set())
    require(set(manifest) == expected, 'result schema inventory mismatch')
    method = json.loads((directory/'method.json').read_text())
    require(method.get('schema') == 'strong-densovirus-method-v1' and method.get('scope') == SCOPE and
            method.get('row',{}).get('run_accession') == status['run_accession'], 'invalid method schema')
    require(hashlib.sha256(encoded(method)).hexdigest() == status['fingerprint'], 'method fingerprint mismatch')
    require(isinstance(status.get('stage'),str) and (status.get('error') is None if ok else bool(status.get('error'))), 'missing method outcome reason')
    if ok:
        assets = assets or Path('/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/assets')
        require(sha(assets/'runtime.sif') == method.get('runtime_sha256'), 'validation runtime checksum mismatch')
        command = [executable,'exec','--cleanenv']
        for bind in (assets,directory):
            command += ['--bind',f'{bind.resolve()}:{bind.absolute()}']
        command += [str(assets/'runtime.sif'),'samtools']
        for tool_args in (['quickcheck',str(directory/'mapped.bam')], ['idxstats',str(directory/'mapped.bam')]):
            result = subprocess.run(command+tool_args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
            require(result.returncode == 0, 'BAM or index validation failed: '+result.stderr[:300])
        result = subprocess.run(command+['view','-H',str(directory/'mapped.bam')],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        require(result.returncode == 0, 'BAM header validation failed')
        observed_refs = {}
        for line in result.stdout.splitlines():
            if line.startswith('@SQ\t'):
                tags = dict(field.split(':',1) for field in line.split('\t')[1:])
                observed_refs[tags['SN']] = int(tags['LN'])
        require(observed_refs == method.get('reference_dictionary'), 'BAM reference dictionary mismatch')
        result = subprocess.run(command+['view','-c','-F','4',str(directory/'mapped.bam')],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        require(result.returncode == 0 and result.stdout.strip().isdigit(), 'BAM record validation failed')
        bam_count = int(result.stdout)
        metrics = json.loads((directory/'metrics.json').read_text())
        for key in ('mapped_templates','unique_templates','ambiguous_templates','duplicate_templates','deduplicated_templates','secondary_alignments'):
            require(type(metrics.get(key)) is int and metrics[key] >= 0, f'invalid metric: {key}')
        require(metrics['unique_templates'] + metrics['ambiguous_templates'] == metrics['mapped_templates'] and
                metrics['duplicate_templates'] + metrics['deduplicated_templates'] == metrics['mapped_templates'], 'metric counts inconsistent')
        require(bam_count == metrics['alignment_records'], 'BAM alignment count mismatch')
        indexed = subprocess.run(command+['view','-c','-F','4','-M','-X',str(directory/'mapped.bam'),
            str(directory/'mapped.bam.bai'),*observed_refs],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        require(indexed.returncode == 0 and indexed.stdout.strip().isdigit() and int(indexed.stdout) == bam_count,
                'BAM index traversal failed or differs from sequential record count: '+indexed.stderr[:300])
        require((status['status'] == 'no_hits') == (metrics['mapped_templates'] == 0), 'inconsistent no-hit result')
        with (directory/'templates.tsv').open() as handle:
            rows = csv.DictReader(handle,delimiter='\t')
            count = 0
            for row in rows:
                require(row['assignment'] in {'unique','ambiguous'} and re.fullmatch('[a-f0-9]{64}',row['fragment_sha256']), 'invalid template schema')
                require(isinstance(json.loads(row['alignments']),list) and isinstance(json.loads(row['best_references']),list), 'invalid template mappings')
                count += 1
            require(count == metrics['mapped_templates'], 'template table count mismatch')
        contamination = json.loads((directory/'contamination.json').read_text())
        require(contamination.get('scope') == SCOPE and type(contamination.get('total_reads')) is int and contamination['total_reads'] > 0, 'invalid contamination schema')
        assembly = json.loads((directory/'assembly.json').read_text())
        require(assembly.get('status') in {'assembled','no_contigs','no_candidates','not_applicable_long_read'} and type(assembly.get('candidate_reads')) is int, 'invalid assembly schema')
        with (directory/'coverage.tsv').open() as handle:
            coverage = list(csv.DictReader(handle,delimiter='\t'))
        require(len(coverage) == len(observed_refs) and {r['reference_id'] for r in coverage} == set(observed_refs), 'coverage reference inventory mismatch')
        for row in coverage:
            length = observed_refs[row['reference_id']]
            require(int(row['length']) == length and 0 <= float(row['breadth_10x']) <= float(row['breadth_3x']) <= float(row['breadth_1x']) <= 1 and
                    0 <= int(row['divergent_positions']) <= int(row['callable_positions']) <= length and
                    float(row['mean_depth']) >= 0 and float(row['median_depth']) >= 0, 'invalid coverage schema')
        consensus = list(fasta(directory/'consensus.fasta'))
        require(len({r for r,s in consensus}) == len(consensus) and all(r in observed_refs and len(s) == observed_refs[r] and re.fullmatch('[ACGTN]+',s) for r,s in consensus), 'invalid consensus schema')
        contigs = list(fasta(directory/'assembly.contigs.fasta'))
        require(len(contigs) == assembly.get('contig_count') and all(re.fullmatch('[ACGTN]+',s) for r,s in contigs), 'assembly contig count/sequence mismatch')
        require((assembly['status'] == 'assembled') == bool(contigs), 'assembly status/contig mismatch')
        require((assembly['status'] == 'not_applicable_long_read') == (method['row']['preset'] != 'sr'), 'assembly/preset mismatch')
        validate_semantics(directory,method,status,metrics,contamination,assembly,observed_refs,assets)
    return status


def validate_semantics(directory, method, status, metrics, contamination, assembly, observed_refs, assets):
    # Global uniqueness and exact-median state grow with the library. Keep them
    # execute-local, outside the immutable result, with a bounded SQLite cache.
    with tempfile.TemporaryDirectory(prefix='strong-validation-',
            dir=os.environ.get('_CONDOR_SCRATCH_DIR')) as scratch:
        db = sqlite3.connect(Path(scratch)/'validation.sqlite')
        try:
            db.execute('pragma cache_size=-8192')
            db.execute('pragma temp_store=FILE')
            db.execute('create table names (name text primary key)')
            db.execute('create table representatives (signature text primary key, name text not null)')
            db.execute('create table inserts (value text not null)')
            return _validate_semantics(directory,method,status,metrics,contamination,assembly,observed_refs,assets,db)
        finally:
            db.close()


def _validate_semantics(directory, method, status, metrics, contamination, assembly, observed_refs, assets, db):
    """Reject individually plausible fields that contradict the other artifacts."""
    def natural(value, label, maximum=None):
        require(type(value) is int and value >= 0 and (maximum is None or value <= maximum),
                f'invalid nonnegative count: {label}')
        return value

    def number(value, label, minimum=0, maximum=None):
        require(type(value) in (int,float) and math.isfinite(value) and value >= minimum and
                (maximum is None or value <= maximum), f'invalid finite number: {label}')
        return value

    def equal_number(value, expected, label):
        number(value,label)
        require(math.isclose(value,expected,rel_tol=1e-10,abs_tol=1e-10),f'inconsistent {label}')

    def table(filename, fields):
        with (directory/filename).open() as handle:
            reader = csv.DictReader(handle,delimiter='\t')
            require(reader.fieldnames is not None and len(reader.fieldnames) == len(fields) and
                    set(reader.fieldnames) == set(fields),f'invalid required fields: {filename}')
            for row in reader:
                require(None not in row and all(v is not None for v in row.values()),
                        f'invalid row width: {filename}')
                yield row

    def table_int(value, label, maximum=None):
        require(isinstance(value,str) and re.fullmatch(r'[0-9]+',value),f'invalid table count: {label}')
        return natural(int(value),label,maximum)

    require(sha(assets/'reference-lock.json') == method['asset_lock_sha256'], 'validation reference lock mismatch')
    refs,metadata,_ = validate_assets(assets,assets/'reference-lock.json')
    require({r:len(s) for r,s in refs.items()} == observed_refs, 'validation reference inventory mismatch')
    roles = {r['role'] for r in metadata.values()}
    total_reads = natural(metrics.get('total_input_reads'),'total_input_reads')
    total_templates = natural(metrics.get('total_input_templates'),'total_input_templates',total_reads)
    require(0 < total_templates <= total_reads <= 2*total_templates, 'impossible input read/template denominator')
    if status['observed_layout'] == 'SE':
        require(total_reads == total_templates, 'single-read denominator mismatch')
    elif status['observed_layout'] == 'PE':
        require(total_reads == 2*total_templates, 'paired-read denominator mismatch')
    else:
        require(status['observed_layout'] == 'PE_with_orphans' and total_templates < total_reads < 2*total_templates,
                'invalid observed layout or mixed-read denominator')
    counters = ('mapped_templates','unique_templates','ambiguous_templates','deduplicated_templates',
                'duplicate_templates','alignment_records','secondary_alignments','supplementary_alignments',
                'primary_mapq20_records','proper_pair_templates','junction_hypothesis_templates',
                'clipped_templates','viral_candidate_templates','deduplicated_viral_candidate_templates',
                'assembly_candidate_reads')
    for key in counters:
        natural(metrics.get(key),key)
    require(metrics['mapped_templates'] <= total_templates, 'mapped/input template count mismatch')
    expected = collections.Counter()
    expected_template_roles,expected_read_roles,expected_ambiguous_roles = (collections.Counter() for _ in range(3))
    insert_count = 0
    mapped_input_reads = 0
    template_rows = table('templates.tsv',TEMPLATE_FIELDS)
    for row in template_rows:
        name = row['template']
        require(name,'duplicate or missing template name')
        try:
            db.execute('insert into names values (?)',(name,))
        except sqlite3.IntegrityError:
            raise ValueError('duplicate or missing template name') from None
        require(row['assignment'] in {'unique','ambiguous'} and re.fullmatch('[a-f0-9]{64}',row['fragment_sha256']), 'invalid template assignment/hash')
        alignments = json.loads(row['alignments'])
        require(isinstance(alignments,list) and alignments,'missing template alignments')
        for hit in alignments:
            require(isinstance(hit,dict) and set(hit) == {'reference','start','cigar','mate','flag','mapq','score'}, 'invalid template alignment fields')
            require(hit['reference'] in refs, 'invalid template alignment reference')
            natural(hit['start'],'alignment start',len(refs[hit['reference']])-1)
            natural(hit['flag'],'alignment flag',65535)
            natural(hit['mate'],'alignment mate',2)
            natural(hit['mapq'],'alignment MAPQ',255)
            require(type(hit['score']) is int and not hit['flag'] & 4, 'invalid alignment score/flag')
            require(hit['mate'] == (1 if hit['flag'] & 64 else 2 if hit['flag'] & 128 else 0), 'alignment mate/flag mismatch')
            ops = CIGAR.findall(hit['cigar'])
            require(ops and ''.join(n+op for n,op in ops) == hit['cigar'] and all(int(n)>0 for n,op in ops), 'invalid alignment CIGAR')
        primary = [r for r in alignments if not r['flag'] & (256|2048)]
        by_mate = {}
        for hit in alignments:
            if not hit['flag'] & 2048:
                scores = by_mate.setdefault(hit['mate'],{})
                scores[hit['reference']] = max(scores.get(hit['reference'],-10**9),hit['score'])
        require(by_mate,'template lacks scored primary/secondary alignment')
        by_ref = collections.Counter()
        mate_best = []
        for mate,scores in by_mate.items():
            by_ref.update(scores)
            best = {r for r,score in scores.items() if score == max(scores.values())}
            mate_best.append(best)
            role_set = {metadata[r]['role'] for r in best}
            expected_read_roles.update(role_set)
            mate_primary = [r for r in primary if r['mate'] == mate]
            if len(best) > 1 or not mate_primary or any(r['mapq'] < 20 for r in mate_primary):
                expected_ambiguous_roles.update(role_set)
        best_refs = sorted(r for r,score in by_ref.items() if score == max(by_ref.values()))
        unique = len(best_refs) == 1 and bool(set.intersection(*mate_best)) and bool(primary) and all(r['mapq'] >= 20 for r in primary)
        require(json.loads(row['best_references']) == best_refs and row['assignment'] == ('unique' if unique else 'ambiguous'), 'template best-reference/assignment mismatch')
        all_roles = {metadata[r['reference']]['role'] for r in alignments}
        expected_template_roles.update({metadata[r]['role'] for r in set.union(*mate_best)})
        read_count = table_int(row['input_read_count'],'template input read count',2)
        require(read_count == (2 if any(r['flag'] & 1 for r in alignments) else 1), 'template read count/paired flag mismatch')
        mapped_input_reads += read_count
        placements = sorted((r['mate'],r['reference'],r['start'],r['cigar'],bool(r['flag'] & 16)) for r in alignments)
        signature = hashlib.sha256(encoded([row['fragment_sha256'],placements])).hexdigest()
        representative = db.execute('select name from representatives where signature=?',(signature,)).fetchone()
        duplicate = representative[0] if representative else ''
        require(row['duplicate_of'] == duplicate, 'inconsistent duplicate representative')
        if not duplicate: db.execute('insert into representatives values (?,?)',(signature,name))
        expected['mapped_templates'] += 1
        expected['unique_templates' if unique else 'ambiguous_templates'] += 1
        expected['duplicate_templates' if duplicate else 'deduplicated_templates'] += 1
        expected['alignment_records'] += len(alignments)
        expected['secondary_alignments'] += sum(bool(r['flag'] & 256) for r in alignments)
        expected['supplementary_alignments'] += sum(bool(r['flag'] & 2048) for r in alignments)
        expected['primary_mapq20_records'] += sum(r['mapq'] >= 20 for r in primary)
        proper = any(r['flag'] & 2 for r in primary)
        clipped = any(any(op in 'SH' for _,op in CIGAR.findall(r['cigar'])) for r in primary)
        junction = any('vector' in role or role == 'adapter' for role in all_roles) and bool(all_roles & VIRAL)
        for key,value in [('proper_pair',proper),('clipped',clipped),('junction_hypothesis',junction)]:
            require(table_int(row[key],key,1) == int(value),f'inconsistent template {key}')
        expected['proper_pair_templates'] += proper
        expected['clipped_templates'] += clipped
        expected['junction_hypothesis_templates'] += junction
        insert = table_int(row['insert_size'],'insert size')
        if insert:
            db.execute('insert into inserts values (?)',(str(insert),))
            insert_count += 1
        viral = bool(all_roles & VIRAL)
        expected['viral_candidate_templates'] += viral
        if viral and not duplicate:
            expected['deduplicated_viral_candidate_templates'] += 1
            expected['assembly_candidate_reads'] += read_count
    require(mapped_input_reads <= total_reads, 'mapped read/input denominator mismatch')
    for key in counters:
        require(metrics[key] == expected[key],f'template/metric mismatch: {key}')
    equal_number(metrics.get('proper_pair_fraction'),expected['proper_pair_templates']/expected['mapped_templates'] if expected['mapped_templates'] else 0,'proper pair fraction')
    if metrics.get('median_insert_size') is not None:
        number(metrics['median_insert_size'],'median insert size',minimum=1)
    middle = [int(row[0]) for row in db.execute('select value from inserts order by length(value),value limit ? offset ?',
        (2 if insert_count % 2 == 0 else 1,(insert_count-1)//2))] if insert_count else []
    require(metrics.get('median_insert_size') == (statistics.mean(middle) if middle else None), 'insert median mismatch')
    for key,want,maximum in [('marker_template_counts',expected_template_roles,metrics['mapped_templates']),
                             ('marker_read_counts',expected_read_roles,total_reads),
                             ('ambiguous_marker_read_counts',expected_ambiguous_roles,total_reads)]:
        for record in (metrics,contamination):
            values = record.get(key)
            require(isinstance(values,dict) and set(values) <= roles,f'invalid marker roles: {key}')
            for role,value in values.items(): natural(value,key,maximum)
            require(values == dict(want),f'marker count mismatch: {key}')
    for key in ('total_reads','total_templates','mapped_templates','junction_hypothesis_templates'):
        natural(contamination.get(key),key)
    require(contamination.get('total_reads') == total_reads and contamination.get('total_templates') == total_templates and
            contamination.get('mapped_templates') == metrics['mapped_templates'] and
            contamination.get('junction_hypothesis_templates') == metrics['junction_hypothesis_templates'], 'contamination denominator/count mismatch')
    hits = natural(contamination.get('adapter_read_hits'),'adapter_read_hits',total_reads)
    equal_number(contamination.get('adapter_read_fraction'),hits/total_reads,'adapter fraction')
    fractions = contamination.get('marker_read_fractions')
    require(isinstance(fractions,dict) and set(fractions) == set(expected_read_roles), 'marker fraction inventory mismatch')
    for role,count in expected_read_roles.items():
        equal_number(fractions[role],count/total_reads,'marker fraction')
    require(contamination.get('marker_fraction_denominator') == MARKER_DENOMINATOR and
            contamination.get('unmeasured') == UNMEASURED and isinstance(contamination.get('junction_interpretation'),str) and
            contamination['junction_interpretation'], 'missing contamination scope/denominator fields')
    coverage_fields = ['reference_id','length','breadth_1x','breadth_3x','breadth_10x','mean_depth','median_depth',
                       'callable_positions','divergent_positions','divergence','intervals_0based_halfopen']
    coverage = list(table('coverage.tsv',coverage_fields))
    require(len(coverage) == len(refs) and {r['reference_id'] for r in coverage} == set(refs), 'coverage inventory mismatch')
    consensus = list(fasta(directory/'consensus.fasta'))
    require(len(dict(consensus)) == len(consensus),'duplicate consensus identifier')
    consensus = dict(consensus)
    callable_refs = set()
    for row in coverage:
        ref = row['reference_id']; length = len(refs[ref])
        require(table_int(row['length'],'reference length') == length,'coverage reference length mismatch')
        breadths = [float(row[f'breadth_{d}x']) for d in (1,3,10)]
        for value in breadths:
            number(value,'coverage breadth',maximum=1)
            require(math.isclose(value*length,round(value*length),abs_tol=1e-7), 'nonintegral breadth coordinate count')
        require(breadths[0] >= breadths[1] >= breadths[2], 'nonmonotonic coverage breadth')
        number(float(row['mean_depth']),'mean depth',maximum=metrics['unique_templates'])
        number(float(row['median_depth']),'median depth',maximum=metrics['unique_templates'])
        intervals = json.loads(row['intervals_0based_halfopen']); require(isinstance(intervals,list),'invalid coverage intervals')
        last = -1; covered = 0
        for interval in intervals:
            require(isinstance(interval,list) and len(interval) == 2 and all(type(n) is int for n in interval) and
                    last < interval[0] < interval[1] <= length,'invalid coverage interval bounds/order')
            last = interval[1]; covered += interval[1]-interval[0]
        equal_number(breadths[0],covered/length,'coverage intervals/breadth')
        callable_positions = table_int(row['callable_positions'],'callable positions',round(breadths[1]*length))
        differences = table_int(row['divergent_positions'],'divergent positions',callable_positions)
        if callable_positions:
            callable_refs.add(ref)
            require(ref in consensus, 'missing callable consensus')
            sequence = consensus[ref]
            require(len(sequence) == length and re.fullmatch('[ACGTN]+',sequence) and
                    sum(base != 'N' for base in sequence) == callable_positions, 'consensus callable-position mismatch')
            require(sum(base != 'N' and base != refs[ref][i] for i,base in enumerate(sequence)) == differences,
                    'consensus divergence count mismatch')
            equal_number(float(row['divergence']),differences/callable_positions,'consensus divergence')
        else:
            require(row['divergence'] == '', 'uncallable reference has divergence')
    require(set(consensus) == callable_refs, 'consensus/callable reference inventory mismatch')
    contigs = list(fasta(directory/'assembly.contigs.fasta'))
    require(len(dict(contigs)) == len(contigs) and all(len(seq) >= 200 and re.fullmatch('[ACGTN]+',seq) for name,seq in contigs), 'invalid assembly contig sequence/identifier')
    natural(assembly.get('contig_count'),'contig count')
    require(assembly['contig_count'] == len(contigs), 'assembly contig inventory mismatch')
    require(natural(assembly.get('candidate_reads'),'candidate reads',total_reads) == expected['assembly_candidate_reads'] and
            natural(assembly.get('candidate_templates'),'candidate templates',total_templates) == expected['deduplicated_viral_candidate_templates'], 'assembly candidate/template mismatch')
    outcome = ('not_applicable_long_read' if method['row']['preset'] != 'sr' else
               'assembled' if contigs else 'no_contigs' if assembly['candidate_reads'] else 'no_candidates')
    require(assembly.get('status') == outcome,'assembly candidate/status mismatch')
    require((isinstance(assembly.get('reason'),str) and bool(assembly['reason'])) if outcome == 'not_applicable_long_read' else
            ('reason' in assembly and assembly['reason'] is None), 'missing assembly status reason')
    require(all(isinstance(assembly.get(key),str) and assembly[key] for key in ('candidate_policy','limitations')), 'missing assembly method fields')
    support = assembly.get('support')
    require(isinstance(support,dict) and set(support) == {'mapped_records','proper_pair_records'}, 'invalid assembly support fields')
    natural(support['mapped_records'],'assembly mapped records',total_reads)
    natural(support['proper_pair_records'],'assembly proper-pair records',support['mapped_records'])
    require(contigs or support == {'mapped_records':0,'proper_pair_records':0}, 'assembly support without contigs')
    feature_fields = ['contig','length','longest_stop_free_orf_aa','exact_terminal_inverted_repeat_bp']
    feature_rows = list(table('assembly-contigs.tsv',feature_fields))
    require(len(feature_rows) == len(contigs) and len({r['contig'] for r in feature_rows}) == len(contigs), 'assembly feature inventory mismatch')
    features = {row['contig']:row for row in assembly_features(contigs)}
    for row in feature_rows:
        require(row['contig'] in features,'unknown contig feature identifier')
        for key in feature_fields[1:]:
            require(table_int(row[key],key) == features[row['contig']][key],f'assembly feature mismatch: {key}')
    contig_lengths = {r:len(s) for r,s in contigs}
    with (directory/'assembly.paf').open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            require(len(fields) >= 12 and fields[0] in contig_lengths and fields[5] in refs and fields[4] in {'+','-'}, 'invalid assembly PAF identifiers')
            qlen,qstart,qend,tlen,tstart,tend,matches,block,mapq = map(int,[fields[i] for i in (1,2,3,6,7,8,9,10,11)])
            require(qlen == contig_lengths[fields[0]] and tlen == len(refs[fields[5]]) and
                    0 <= qstart < qend <= qlen and 0 <= tstart < tend <= tlen and
                    0 <= matches <= block and block > 0 and 0 <= mapq <= 255, 'invalid assembly PAF bounds/counts')


def assembly_features(contigs):
    rows = []
    for name, seq in contigs:
        longest = 0
        for strand in (seq,rc(seq)):
            for offset in range(3):
                run = 0
                for i in range(offset,len(strand)-2,3):
                    if strand[i:i+3] in {'TAA','TAG','TGA'}: run = 0
                    else: run += 1; longest = max(longest,run)
        itr = 0
        for left,right in zip(seq[:len(seq)//2],rc(seq[len(seq)-len(seq)//2:])):
            if left != right:
                break
            itr += 1
        if itr < 10:
            itr = 0
        rows.append(dict(contig=name,length=len(seq),longest_stop_free_orf_aa=longest,
                         exact_terminal_inverted_repeat_bp=itr))
    return rows


def execute_analysis(row, refs, metadata, output, scratch, runtime, stage):
    run = row['run_accession']
    cpus = int(row.get('cpus') or 2)
    raw = scratch/'fastq'; raw.mkdir()
    sra = scratch/'sra'; sra.mkdir()
    stage[0] = 'acquisition'
    runtime.run(['prefetch','--max-size','u','--output-directory',sra,run])
    source = sra/run/f'{run}.sra'
    require(source.is_file(), 'prefetch produced no SRA')
    runtime.run(['fasterq-dump','--split-3','--size-check','off','-e',cpus,'-t',scratch/'tmp','-O',raw,source])
    # Extraction is complete; the SRA is not used by any later analysis stage.
    shutil.rmtree(sra)
    stage[0] = 'input_validation'
    files = sorted(p for p in raw.glob('*.fastq') if p.stat().st_size)
    require(files, 'no nonempty FASTQ produced')
    one,two,orphan = (raw/f'{run}{suffix}.fastq' for suffix in ('_1','_2',''))
    require(set(files) <= {one,two,orphan}, 'unexpected FASTQ filenames')
    total_reads = adapter_hits = 0
    adapters = [sequence for ref,sequence in refs.items() if metadata[ref]['role'] == 'adapter']
    for path in files:
        for _, seq, _ in fastq(path):
            total_reads += 1
            adapter_hits += any(adapter in seq or rc(adapter) in seq for adapter in adapters)
    require(total_reads, 'empty FASTQ input')
    paired = one in files and two in files
    paired_templates = 0
    if paired:
        for left,right in itertools.zip_longest(fastq(one),fastq(two)):
            require(left and right and left[0] == right[0], 'paired FASTQs have unequal counts or mismatched template IDs')
            paired_templates += 1
    batches = [[one,two]] if paired else []
    batches += [[path] for path in files if not paired or path not in (one,two)]
    observed = 'PE_with_orphans' if paired and orphan in files else 'PE' if paired else 'SE'
    stage[0] = 'mapping'
    parts = []
    for i, batch in enumerate(batches):
        sam = scratch/f'part-{i}.sam'
        with sam.open('w') as handle:
            runtime.run(['minimap2','-ax',row['preset'],'--secondary=yes','-N','50','-t',cpus,
                         runtime.assets/('competitive.sr.mmi' if row['preset'] == 'sr' else 'competitive.fasta'),*batch],stdout=handle)
        bam = scratch/f'part-{i}.bam'
        runtime.run(['samtools','view','-b','-o',bam,sam]); sam.unlink()
        parts.append(bam)
    merged = scratch/'all.bam'
    runtime.run(['samtools','merge','-f',merged,*parts])
    for part in parts: part.unlink()
    named = scratch/'by-name.bam'
    runtime.run(['samtools','sort','-n','-@',cpus,'-T',scratch/'sort','-o',named,merged])
    ordered = scratch/'by-name.sam'
    with ordered.open('w') as handle: runtime.run(['samtools','view',named],stdout=handle)
    stage[0] = 'metrics'
    with ordered.open() as handle: metrics = summarize_sam(handle,refs,metadata,output)
    ordered.unlink(); named.unlink()
    metrics['total_input_reads'] = total_reads
    metrics['total_input_templates'] = total_reads-paired_templates
    write_json(output/'metrics.json',metrics)
    filtered = scratch/'selected.bam'
    runtime.run(['samtools','view','-b','-N',output/'.mapped-names','-o',filtered,merged])
    runtime.run(['samtools','sort','-@',cpus,'-T',scratch/'sort-output','-o',output/'mapped.bam',filtered])
    runtime.run(['samtools','index',output/'mapped.bam'])
    runtime.run(['samtools','quickcheck',output/'mapped.bam'])
    runtime.run(['samtools','idxstats',output/'mapped.bam'])
    merged.unlink(); filtered.unlink()
    write_json(output/'contamination.json',dict(scope=SCOPE,total_reads=total_reads,total_templates=total_reads-paired_templates,
        mapped_templates=metrics['mapped_templates'],adapter_read_hits=adapter_hits,
        adapter_read_fraction=adapter_hits/total_reads,
        marker_template_counts=metrics['marker_template_counts'],
        marker_read_counts=metrics['marker_read_counts'],
        ambiguous_marker_read_counts=metrics['ambiguous_marker_read_counts'],
        marker_read_fractions={k:v/total_reads for k,v in metrics['marker_read_counts'].items()},
        marker_fraction_denominator=MARKER_DENOMINATOR,
        junction_hypothesis_templates=metrics['junction_hypothesis_templates'],
        junction_interpretation='Cross-role mate/supplementary/secondary mappings are hypotheses, not validated integrations.',
        unmeasured=UNMEASURED))
    stage[0] = 'assembly'
    db = sqlite3.connect(scratch/'candidate.sqlite')
    db.execute('create table candidates (name text primary key)')
    with (output/'.candidate-names').open() as handle:
        db.executemany('insert into candidates values (?)', ((line.strip(),) for line in handle))
    candidate = scratch/'candidates.fastq'
    candidate_reads = 0
    with candidate.open('w') as handle:
        for path in files:
            for name,seq,quality in fastq(path):
                if db.execute('select 1 from candidates where name=?',(name,)).fetchone():
                    handle.write(f'@{name}\n{seq}\n+\n{quality}\n'); candidate_reads += 1
    db.close()
    (scratch/'candidate.sqlite').unlink()
    require(candidate_reads == metrics['assembly_candidate_reads'], 'candidate read/template selection mismatch')
    contigs = output/'assembly.contigs.fasta'; contigs.touch()
    paf = output/'assembly.paf'; paf.touch()
    pair_support = dict(mapped_records=0,proper_pair_records=0)
    if candidate_reads and row['preset'] == 'sr':
        runtime.run(['megahit','-r',candidate,'-o',scratch/'megahit','-t',cpus,
                     '-m','1000000000','--min-contig-len','200'])
        built = scratch/'megahit/final.contigs.fa'
        require(built.is_file(), 'MEGAHIT exited without final contigs file')
        shutil.copyfile(built,contigs)
        candidate.unlink()
        shutil.rmtree(scratch/'megahit')
        if contigs.stat().st_size:
            with paf.open('w') as handle:
                runtime.run(['minimap2','-x','asm5','--secondary=yes','-N','50',runtime.assets/'competitive.fasta',contigs],stdout=handle)
            # Preserve the original-library denominator and pairing. Stream all
            # records and count mapped primaries only; never retain a second SAM.
            for i,batch in enumerate(batches):
                with runtime.stream(['minimap2','-ax','sr','--secondary=yes','-N','50',
                                     '-t',cpus,contigs,*batch]) as handle:
                    for line in handle:
                        if line.startswith('@'): continue
                        flag = int(line.split('\t')[1])
                        if not flag & (4|256|2048):
                            pair_support['mapped_records'] += 1
                            pair_support['proper_pair_records'] += bool(flag & 2)
    features = assembly_features(list(fasta(contigs)))
    write_tsv(output/'assembly-contigs.tsv', ['contig','length','longest_stop_free_orf_aa','exact_terminal_inverted_repeat_bp'],features)
    write_json(output/'assembly.json',dict(status='not_applicable_long_read' if row['preset'] != 'sr' else 'assembled' if features else 'no_contigs' if candidate_reads else 'no_candidates',
        reason='MEGAHIT 1.2.9 is a short-read assembler; qualifying long reads remain mapped unassembled evidence.' if row['preset'] != 'sr' else None,
        candidate_reads=candidate_reads,candidate_templates=metrics['deduplicated_viral_candidate_templates'],
        contig_count=len(features),support=pair_support,
        candidate_policy='All viral/EVE mapped templates including ambiguous candidates; deterministic coordinate+CIGAR+orientation+fragment dedup; include original mates.',
        limitations='Stop-free ORFs and exact terminal inverted repeats are descriptive; no gene annotation or productive infection claim. Assembly support uses original full-library read batches.'))
    for name in ('.mapped-names','.candidate-names'): (output/name).unlink()
    return metrics, observed


def recover_transaction(transaction, stage_root, run, fingerprint, producer_worker, manifest, lock,
                        assets, executable='apptainer'):
    """Validate and publish completed evidence without rerunning or relabeling its producer."""
    require(re.fullmatch('[DES]RR[0-9]+',run) and re.fullmatch('[a-f0-9]{64}',fingerprint),
            'invalid recovery identity')
    transaction,stage_root = Path(transaction).absolute(),Path(stage_root).absolute()
    require(transaction.parent == stage_root and re.fullmatch(r'\.'+run+r'\.txn\.[a-f0-9]{32}',transaction.name),
            'unsafe recovery transaction path')
    require(stage_root.is_dir() and not stage_root.is_symlink(), 'unsafe recovery staging root')
    with Path(manifest).open() as handle:
        rows = [r for r in csv.DictReader(handle,delimiter='\t') if r.get('run_accession') == run]
    require(len(rows) == 1,'recovery manifest must contain exactly one matching run')
    with (stage_root/f'.{run}.lock').open('a') as lock_handle:
        fcntl.flock(lock_handle,fcntl.LOCK_EX)
        final = stage_root/run
        require(not transaction.is_symlink() and not final.is_symlink(), 'unsafe recovery evidence symlink')
        require(not (transaction.exists() and final.exists()), 'recovery final already exists')
        target = transaction if transaction.exists() else final
        require(target.is_dir() and not target.is_symlink(), 'missing or unsafe recovery evidence')
        method = json.loads((target/'method.json').read_text())
        require(hashlib.sha256(encoded(method)).hexdigest() == fingerprint and
                method.get('row') == rows[0] and method.get('worker_sha256') == sha(producer_worker) and
                method.get('asset_lock_sha256') == sha(lock) and
                method.get('assets_manifest_sha256') == sha(Path(assets)/'assets.json'),
                'recovery producer/input identity differs')
        validate_assets(Path(assets),Path(lock))
        status = validate_result(target,run,fingerprint,Path(assets),executable)
        require(status['status'] in {'success','no_hits'} and status['exit_code'] == 0,
                'recovery requires completed successful analysis')
        if target == transaction:
            transaction.rename(final)
            fd = os.open(stage_root,os.O_RDONLY)
            try: os.fsync(fd)
            finally: os.close(fd)
        return 0


def worker(args):
    require(re.fullmatch('[DES]RR[0-9]+',args.run), 'invalid run accession')
    with args.manifest.open() as handle:
        rows = [r for r in csv.DictReader(handle,delimiter='\t') if r.get('run_accession') == args.run]
    require(len(rows) == 1, 'manifest must contain exactly one matching run row')
    row = rows[0]
    require(row.get('layout') in {'PE','SE'} and row.get('preset') in {'sr','map-ont','map-pb','map-hifi'}, 'invalid layout or minimap2 preset')
    require(str(row.get('cpus','2')).isdigit() and int(row.get('cpus','2')) > 0, 'invalid CPUs')
    assets = args.assets.absolute(); stage_root = args.staging_root.absolute(); scratch_root = args.scratch_root.absolute()
    stage_root.mkdir(parents=True,exist_ok=True); scratch_root.mkdir(parents=True,exist_ok=True)
    with (stage_root/f'.{args.run}.lock').open('a') as lock_handle:
        fcntl.flock(lock_handle,fcntl.LOCK_EX)
        # Under the per-run lock, old scratch is abandoned even if assets fail validation.
        for stale in scratch_root.glob(f'.strong-{args.run}-*'):
            require(stale.is_dir() and not stale.is_symlink(), 'unsafe stale scratch')
            shutil.rmtree(stale)
        frozen = json.loads(args.lock.read_text())
        asset_error = None
        try:
            refs,metadata,asset_manifest = validate_assets(assets,args.lock)
        except (ValueError,KeyError,OSError) as exc:
            asset_error = exc
        method = dict(schema='strong-densovirus-method-v1',method_version=METHOD_VERSION,validator_version=VALIDATOR_VERSION,scope=SCOPE,row=row,
            asset_lock_sha256=sha(args.lock),assets_manifest_sha256=sha(assets/'assets.json') if (assets/'assets.json').is_file() else None,
            asset_validation_error=str(asset_error) if asset_error else None,
            worker_sha256=sha(Path(__file__)),mapping=['-ax',row['preset'],'--secondary=yes','-N','50'],
            mapping_reference='competitive.sr.mmi' if row['preset'] == 'sr' else 'competitive.fasta',
            assignment='sum best AS per mate/reference; equal-best references, primary MAPQ<20, or incompatible best mate references are ambiguous',
            dedup='queryname order; exact canonical fragment plus all coordinate/CIGAR/orientation placements; retain lexicographically natural first template',
            consensus='unique deduplicated templates only; overlapping mates count once; base Q>=20; depth>=3 and allele fraction>=0.75',
            contamination_scope=SCOPE,reference_count=len(frozen['records']),
            reference_dictionary={r['reference_id']:r['length'] for r in frozen['records']},
            runtime_sha256=frozen['runtime']['sha256'],python_version=sys.version,
            scratch_policy='Reclaim SRA and obsolete SAM/BAM/assembler intermediates at last use; stream original-library support SAM with checked producer exit',
            runtime_versions=frozen['runtime'].get('versions',{}))
        fingerprint = hashlib.sha256(encoded(method)).hexdigest()
        final = stage_root/args.run
        if final.exists() and asset_error is None:
            try:
                status = validate_result(final,args.run,fingerprint,assets,args.apptainer)
                if not status['retryable']:
                    return status['exit_code']
            except (ValueError,KeyError,OSError,json.JSONDecodeError):
                pass
        quarantine = stage_root/'quarantine'
        for stale in [*stage_root.glob(f'.{args.run}.txn.*'), *([final] if final.exists() else [])]:
            quarantine.mkdir(exist_ok=True)
            stale.rename(quarantine/f'{stale.name}.{uuid.uuid4().hex}')
        transaction = stage_root/f'.{args.run}.txn.{uuid.uuid4().hex}'; transaction.mkdir()
        scratch = Path(tempfile.mkdtemp(prefix=f'.strong-{args.run}-',dir=scratch_root))
        runtime = Runtime(assets,scratch,transaction,args.apptainer)
        stage = ['initialization']; observed = 'not_checked'; error = None; outcome = 'method_failure'; code = 20
        started = datetime.datetime.now(datetime.timezone.utc).isoformat()
        (transaction/'commands.log').touch()
        write_json(transaction/'method.json',method)
        def interrupted(signum, frame):
            raise InterruptedError(f'received signal {signum}')
        old_signals = {sig:signal.signal(sig,interrupted) for sig in (signal.SIGTERM,signal.SIGINT)}
        try:
            stage[0] = 'asset_validation'
            if asset_error is not None:
                raise asset_error
            metrics,observed = execute_analysis(row,refs,metadata,transaction,scratch,runtime,stage)
            outcome = 'success' if metrics['mapped_templates'] else 'no_hits'; code = 0
        except (Exception, KeyboardInterrupt) as exc:
            error = f'{type(exc).__name__}: {exc}'
            outcome = 'interrupted' if isinstance(exc,(InterruptedError,KeyboardInterrupt)) else 'acquisition_failure' if stage[0] == 'acquisition' else 'method_failure'
            code = 10 if outcome in {'acquisition_failure','interrupted'} else 20
            for path in list(transaction.iterdir()):
                if path.name not in {'commands.log','method.json'}:
                    if path.is_dir(): shutil.rmtree(path)
                    else: path.unlink()
        finally:
            shutil.rmtree(scratch)
            for sig,old in old_signals.items(): signal.signal(sig,old)
        write_json(transaction/'status.json',dict(schema=SCHEMA,run_accession=args.run,status=outcome,
            exit_code=code,retryable=code == 10,stage=stage[0],error=error,fingerprint=fingerprint,
            observed_layout=observed,declared_layout=row['layout'],started_at=started,
            finished_at=datetime.datetime.now(datetime.timezone.utc).isoformat()))
        checksums(transaction)
        validate_result(transaction,args.run,fingerprint,assets,args.apptainer)
        transaction.rename(final)
        fd = os.open(stage_root,os.O_RDONLY)
        try: os.fsync(fd)
        finally: os.close(fd)
        if error: print(error,file=sys.stderr)
        return code


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action',required=True)
    run = sub.add_parser('run')
    root = Path(__file__).resolve().parents[2]
    run.add_argument('--manifest',type=Path,required=True)
    run.add_argument('--run',required=True)
    run.add_argument('--assets',type=Path,default=Path('/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/assets'))
    run.add_argument('--lock',type=Path,default=root/'provenance/strong-densovirus-reference-lock.json')
    run.add_argument('--staging-root',type=Path,required=True)
    run.add_argument('--scratch-root',type=Path,default=Path(os.environ.get('_CONDOR_SCRATCH_DIR',tempfile.gettempdir())))
    run.add_argument('--apptainer',default='apptainer')
    validate = sub.add_parser('validate')
    validate.add_argument('--result',type=Path,required=True)
    validate.add_argument('--run')
    validate.add_argument('--fingerprint')
    validate.add_argument('--assets',type=Path)
    validate.add_argument('--apptainer',default='apptainer')
    recover = sub.add_parser('recover',help='validate and atomically publish one completed transaction')
    for name in ('transaction','staging-root','producer-worker','manifest','lock','assets'):
        recover.add_argument('--'+name,type=Path,required=True)
    recover.add_argument('--run',required=True)
    recover.add_argument('--fingerprint',required=True)
    recover.add_argument('--apptainer',default='apptainer')
    args = parser.parse_args(argv)
    try:
        if args.action == 'run': return worker(args)
        if args.action == 'recover':
            return recover_transaction(args.transaction,args.staging_root,args.run,args.fingerprint,
                args.producer_worker,args.manifest,args.lock,args.assets,args.apptainer)
        validate_result(args.result,args.run,args.fingerprint,args.assets,args.apptainer)
        return 0
    except (ValueError,KeyError,OSError,json.JSONDecodeError) as exc:
        print(f'{type(exc).__name__}: {exc}',file=sys.stderr)
        return 20


if __name__ == '__main__':
    sys.exit(main())
