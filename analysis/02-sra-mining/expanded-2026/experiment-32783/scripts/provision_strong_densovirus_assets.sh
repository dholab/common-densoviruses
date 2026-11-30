#!/usr/bin/env bash
# Offline by default. A frozen lock is an input, never learned from a download.
set -euo pipefail
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
exec python - "$script_dir/.." "$@" <<'PY'
import argparse, csv, datetime, hashlib, json, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
from urllib.parse import parse_qs, urlparse
from urllib.request import urlopen

ROOT=Path(sys.argv[1]).resolve()
p=argparse.ArgumentParser(description='Provision frozen compact competitive assets; never overwrite invalid staging.')
p.add_argument('--lock',type=Path,default=ROOT/'provenance/strong-densovirus-reference-lock.json')
p.add_argument('--metadata',type=Path,default=ROOT/'references/strong-densovirus-reference-metadata.tsv')
p.add_argument('--destination',required=True,type=Path)
p.add_argument('--download',action='store_true',help='permit checksum-pinned, immutable HTTPS sources only')
p.add_argument('--validate-only',action='store_true')
p.add_argument('--apptainer',default='apptainer')
a=p.parse_args(sys.argv[2:])

def require(condition,message):
    if not condition: raise ValueError(message)

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''): h.update(chunk)
    return h.hexdigest()

def digest(value):
    require(isinstance(value,str) and re.fullmatch('[0-9a-f]{64}',value), 'missing or invalid SHA-256 checksum')

def verify(path,expected):
    digest(expected)
    require(path.is_file() and not path.is_symlink(),f'missing regular asset: {path}')
    require(sha(path)==expected,f'checksum mismatch: {path}')

def immutable(url):
    u=urlparse(url)
    if u.scheme!='https': return False
    if u.hostname=='raw.githubusercontent.com':
        return bool(re.fullmatch(r'/[^/]+/[^/]+/[0-9a-f]{40}/.+',u.path))
    if u.hostname=='eutils.ncbi.nlm.nih.gov' and u.path=='/entrez/eutils/efetch.fcgi':
        q=parse_qs(u.query)
        return q.get('db')==['nuccore'] and q.get('rettype')==['fasta'] and q.get('retmode')==['text'] and all(
            re.fullmatch(r'[A-Z][A-Z_0-9]*\.\d+', x) for x in ','.join(q.get('id',[])).split(','))
    return False

def fasta(path):
    name=None; parts=[]; seen=set()
    with path.open() as f:
        for line in f:
            line=line.strip()
            if not line: continue
            if line.startswith('>'):
                if name is not None: yield name,''.join(parts).upper()
                name=line[1:].split()[0]; parts=[]
                require(name not in seen,f'duplicate source FASTA name: {name}')
                seen.add(name)
            else:
                require(name is not None,'sequence before FASTA header')
                require(re.fullmatch('[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+',line),'invalid nucleotide sequence')
                parts.append(line)
        if name is not None: yield name,''.join(parts).upper()

def execute(image,*args,bind_dirs=()):
    command=[a.apptainer,'exec']
    for directory in dict.fromkeys((image.parent,*bind_dirs)):
        command.extend(['--bind',f'{directory.resolve()}:{directory.absolute()}'])
    return subprocess.check_output([*command,str(image),*args],text=True,stderr=subprocess.PIPE)

def versions(image,expected):
    for tool,want in expected.items():
        observed=execute(image,tool,'--version')
        if tool=='minimap2': valid=observed.strip()==want
        elif tool=='samtools': valid=observed.splitlines()[0]=='samtools '+want
        else: valid=bool(re.search(r'(?<![\d.])'+re.escape(want)+r'(?![\d.])',observed))
        require(valid,f'runtime version mismatch for {tool}: {observed[:100]}')

def index_integrity(directory,records,query_directory=None):
    # Functional smoke checks supplement the lock's complete MMI byte checksum.
    # Interior probes alone cannot establish complete indexed sequence identity.
    query=(query_directory or directory)/'index-probe.fasta'
    sequences=dict(fasta(directory/'competitive.fasta'))
    probes={}
    with query.open('w') as handle:
        for i,r in enumerate(records):
            sequence=sequences[r['reference_id']]
            if len(sequence)<150: continue
            middle=(len(sequence)-150)//2
            starts=sorted(range(len(sequence)-149),key=lambda j:abs(j-middle))
            start=next((j for j in starts if re.fullmatch('[ACGT]{150}',sequence[j:j+150])),None)
            require(start is not None,f"no canonical index probe available for {r['reference_id']}")
            name=f'index_probe_{i}'; probes[name]=r['reference_id']
            handle.write(f'>{name}\n{sequence[start:start+150]}\n')
    try:
        sam=execute(directory/'runtime.sif','minimap2','-ax','sr','--secondary=yes','-N','500','-p','0',
                    str(directory/'competitive.sr.mmi'),str(query),bind_dirs=(query.parent,))
        observed={}; recovered=set()
        for line in sam.splitlines():
            if line.startswith('@SQ\t'):
                fields=dict(x.split(':',1) for x in line.split('\t')[1:])
                require(fields['SN'] not in observed,'duplicate MMI target')
                observed[fields['SN']]=int(fields['LN'])
            elif line and not line.startswith('@'):
                fields=line.split('\t')
                if (not int(fields[1])&4 and fields[2]==probes.get(fields[0])
                    and fields[5]=='150M' and 'NM:i:0' in fields[11:]):
                    recovered.add(fields[0])
        require(observed=={r['reference_id']:r['length'] for r in records},'MMI target dictionary mismatch')
        require(recovered==set(probes),f'index sequence probes failed: {sorted(set(probes)-recovered)}')
    finally: query.unlink(missing_ok=True)

def validate(directory,lock,lock_sha,metadata_sha):
    manifest=json.loads((directory/'assets.json').read_text())
    require(manifest['status']=='validated','uncommitted assets')
    require(manifest['lock_sha256']==lock_sha and manifest['metadata_sha256']==metadata_sha,'asset lock/metadata checksum mismatch')
    required={'competitive.fasta','competitive.fasta.fai','competitive.sr.mmi','runtime.sif','reference-metadata.tsv','reference-lock.json'}
    require(set(manifest['files'])==required,'asset file inventory mismatch')
    # This expected checksum comes from committed provenance, not from the
    # adjacent editable transaction. It covers every indexed base and adapter.
    verify(directory/'competitive.sr.mmi',lock['expected_index_sha256'])
    for name,checksum in manifest['files'].items(): verify(directory/name,checksum)
    require(manifest['files']['runtime.sif']==lock['runtime']['sha256'],'runtime checksum disagrees with lock')
    require(manifest['files']['reference-lock.json']==lock_sha,'staged lock checksum mismatch')
    require(manifest['files']['reference-metadata.tsv']==metadata_sha,'staged metadata checksum mismatch')
    require(manifest['reference_count']==len(lock['records']),'reference count mismatch')
    observed=dict(fasta(directory/'competitive.fasta'))
    require(set(observed)=={r['reference_id'] for r in lock['records']},'FASTA target names mismatch')
    for r in lock['records']:
        sequence=observed[r['reference_id']]
        require(len(sequence)==r['length'] and hashlib.sha256(sequence.encode()).hexdigest()==r['sequence_sha256'],
                f"sequence checksum mismatch: {r['reference_id']}")
    fai={f[0]:int(f[1]) for f in (line.split('\t') for line in (directory/'competitive.fasta.fai').read_text().splitlines())}
    require(fai=={r['reference_id']:r['length'] for r in lock['records']},'FAI dictionary mismatch')
    versions(directory/'runtime.sif',lock['runtime']['versions'])
    # Validation itself is read-only, including on worker-shared staging.
    with tempfile.TemporaryDirectory(prefix='strong-index-check-') as tmp:
        index_integrity(directory,lock['records'],Path(tmp))
    return manifest

work=None
try:
    require(a.destination.is_absolute() and len(a.destination.parts)>3,'destination must be a specific absolute directory')
    lock=json.loads(a.lock.read_text()); lock_sha=sha(a.lock)
    require(lock['schema']=='strong-densovirus-assets-v1','unsupported lock schema')
    digest(lock.get('expected_index_sha256'))
    sources=lock['sources']; records=lock['records']; runtime=lock['runtime']
    require(sources and records,'empty source/reference policy')
    require(len({s['id'] for s in sources})==len(sources),'duplicate source id')
    source_ids={s['id'] for s in sources}
    for s in sources:
        digest(s['sha256'])
        require(Path(s['path']).is_absolute(), 'source cache path must be absolute')
        if s.get('url'): require(immutable(s['url']),f"blocked mutable download; use immutable source: {s['url']}")
    digest(runtime['sha256'])
    require(set(runtime['versions'])=={'minimap2','samtools','prefetch','fasterq-dump','megahit'},'runtime versions must pin all worker tools including assembly')
    names=set()
    for r in records:
        for key in ('reference_id','accession_version','role','taxonomy','taxid','source_id','source_record','description'):
            require(isinstance(r.get(key),str) and r[key].strip(),f'missing taxonomic/source label: {key}')
        require(re.fullmatch(r'[A-Za-z0-9_.-]+',r['reference_id']), 'unsafe reference name')
        require(r['reference_id'] not in names,'duplicate reference name')
        names.add(r['reference_id'])
        require(r['source_id'] in source_ids,'unknown source label')
        require(isinstance(r['length'],int) and 0<r['length']<=30000,'reference exceeds compact sequence bound')
        digest(r['sequence_sha256'])
    require(len(records)<=min(500,lock['limits']['max_records']),'reference record bound exceeded')
    require(sum(r['length'] for r in records)<=min(2000000,lock['limits']['max_bases']),'reference base bound exceeded')
    verify(a.metadata,lock['metadata_sha256'])
    metadata=list(csv.DictReader(a.metadata.open(),delimiter='\t'))
    require(len(metadata)==len(records),'metadata record count mismatch')
    for row,r in zip(metadata,records):
        require(all(row.get(k)==str(v) for k,v in r.items()),'metadata labels/checksum disagree with lock')
    if a.destination.exists():
        validate(a.destination,lock,lock_sha,lock['metadata_sha256'])
        print(f'verified existing assets: {a.destination}'); sys.exit(0)
    require(not a.validate_only,'assets destination does not exist')
    verify(Path(runtime['path']),runtime['sha256'])
    versions(Path(runtime['path']),runtime['versions'])
    a.destination.parent.mkdir(parents=True,exist_ok=True)
    work=Path(tempfile.mkdtemp(prefix='.strong-assets-',dir=a.destination.parent))
    cache=work/'sources'; cache.mkdir()
    sequences={}
    wanted={s['id']:{r['source_record'] for r in records if r['source_id']==s['id']} for s in sources}
    for s in sources:
        source=Path(s['path'])
        if not source.exists():
            require(a.download and s.get('url'),f"missing frozen source (downloads disabled or unavailable): {source}")
            source=cache/s['id']
            with urlopen(s['url'],timeout=120) as response:
                require(immutable(response.geturl()),'blocked redirect to mutable download')
                with source.open('wb') as out: shutil.copyfileobj(response,out)
        verify(source,s['sha256'])
        for name,sequence in fasta(source):
            if name in wanted[s['id']]: sequences[s['id'],name]=sequence
    out=work/'competitive.fasta'
    with out.open('w') as f:
        for r in records:
            key=(r['source_id'],r['source_record'])
            require(key in sequences,f'missing source record: {key}')
            seq=sequences[key]
            require(len(seq)==r['length'] and hashlib.sha256(seq.encode()).hexdigest()==r['sequence_sha256'],
                    f"sequence checksum mismatch: {r['reference_id']}")
            f.write('>'+r['reference_id']+'\n'+''.join(seq[i:i+80]+'\n' for i in range(0,len(seq),80)))
    # Copy instead of linking: downstream changes cannot mutate the original SIF.
    shutil.copyfile(runtime['path'],work/'runtime.sif')
    verify(work/'runtime.sif',runtime['sha256'])
    execute(work/'runtime.sif','samtools','faidx',str(out))
    execute(work/'runtime.sif','minimap2','-x','sr','-d',str(work/'competitive.sr.mmi'),str(out))
    verify(work/'competitive.sr.mmi',lock['expected_index_sha256'])
    index_integrity(work,records)
    shutil.copyfile(a.metadata,work/'reference-metadata.tsv')
    shutil.copyfile(a.lock,work/'reference-lock.json')
    shutil.rmtree(cache)
    manifest={'schema':'strong-densovirus-assets-transaction-v1','status':'validated',
              'created_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'lock_sha256':lock_sha,'metadata_sha256':lock['metadata_sha256'],
              'reference_count':len(records),'reference_bases':sum(r['length'] for r in records),
              'index_preset':'sr','mapping_options':['-ax','sr','--secondary=yes','-N','50'],
              'runtime_versions':runtime['versions'],
              'files':{f.name:sha(f) for f in work.iterdir() if f.is_file()}}
    (work/'assets.json').write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
    validate(work,lock,lock_sha,lock['metadata_sha256'])
    # rename is the only publication point. Refuse to replace an existing directory.
    require(not a.destination.exists(),'destination appeared during provisioning')
    work.rename(a.destination); work=None
    print(f'validated {len(records)} references / {manifest["reference_bases"]} bases: {a.destination}')
except (ValueError,KeyError,OSError,subprocess.CalledProcessError) as error:
    print(f'asset provisioning failed closed: {error}',file=sys.stderr)
    if isinstance(error,subprocess.CalledProcessError): print(error.stderr,file=sys.stderr)
    sys.exit(20)
finally:
    if work is not None: shutil.rmtree(work,ignore_errors=True)
PY
