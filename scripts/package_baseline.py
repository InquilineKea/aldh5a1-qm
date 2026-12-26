"""Sanitize the immutable baseline archives for a later owner-approved deposit.
Original session archives remain unchanged. No network operations or credentials.
"""
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile

ROOT = Path(__file__).resolve().parents[1]
patterns = [re.compile(x) for x in (rb'gh[pousr]_[A-Za-z0-9]{20,}',
                                  rb'github_pat_[A-Za-z0-9_]{30,}',
                                  rb'-----BEGIN (?:RSA |OPENSSH |EC )?PRIVATE KEY-----')]

def excluded(name):
    parts = Path(name).parts
    return (name.startswith(('evidence/', 'prompts/')) or
            any(p in ('env','.venv','site-packages') or p.endswith('.tmp') for p in parts) or
            name in ('logs/install.log', 'logs/mamba.log') or
            Path(name).name in ('kim2009.html','kim2009.xml','kim2009.txt','network2024.html','network2024.txt'))

manifest = {'status':'local upload candidates; NOT deposited or DOI-assigned',
            'repository':'https://github.com/InquilineKea/aldh5a1-qm',
            'archives':[]}
for source, target in [('aldh5a1_qm_core.tgz','aldh5a1_qm_baseline_public.tgz'),
                       ('aldh5a1_md.tgz','aldh5a1_md_baseline_public.tgz')]:
    src = ROOT/'dist'/source; dst = ROOT/'dist'/target
    skipped=[];members=[]
    replacements = ['REPORT.md','README.md','publication/README.md','evidence/README.md']
    with tarfile.open(src,'r:gz') as tin, tarfile.open(dst,'w:gz') as tout:
        for item in tin:
            if not item.isfile(): continue
            if excluded(item.name) or item.name in replacements:
                skipped.append(item.name); continue
            if item.name.startswith('/') or '..' in Path(item.name).parts:
                raise ValueError('Unsafe member path: '+item.name)
            data=tin.extractfile(item).read()
            if any(p.search(data) for p in patterns):
                raise ValueError('Potential credential; content withheld: '+item.name)
            tout.addfile(item,io.BytesIO(data)); members.append(item.name)
        for name in replacements:
            data=(ROOT/name).read_bytes(); info=tarfile.TarInfo(name)
            info.size=len(data);info.mtime=int((ROOT/name).stat().st_mtime)
            tout.addfile(info,io.BytesIO(data));members.append(name)
    manifest['archives'].append({'filename':target,'bytes':dst.stat().st_size,
        'sha256':hashlib.sha256(dst.read_bytes()).hexdigest(),'files':len(members),
        'source_archive':source,'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
        'excluded_or_replaced_members':skipped,
        'optimized_xyz':sum(x.endswith('.opt.xyz') for x in members),
        'hessians':sum(x.endswith('.hessian.npy') for x in members),
        'trajectories':sum(x.endswith('.dcd') for x in members)})
(ROOT/'publication/archive_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
for a in manifest['archives']:
    print(a['filename'],a['bytes'],'bytes;',a['files'],'files;',a['hessians'],'Hessians;',a['trajectories'],'trajectories')
