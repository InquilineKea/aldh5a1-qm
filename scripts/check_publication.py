"""Offline checks on versioned files; reads staged blobs with --staged.
Does not certify scientific interpretation or replace a full credential audit.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

ap = argparse.ArgumentParser()
ap.add_argument('--staged', action='store_true')
a = ap.parse_args()
paths = [p for p in subprocess.check_output(['git', 'ls-files', '-z']).decode().split('\0') if p]
errors, warnings = [], []
counts = Counter()
patterns = [re.compile(x) for x in (
    rb'gh[pousr]_[A-Za-z0-9]{20,}', rb'github_pat_[A-Za-z0-9_]{30,}',
    rb'AKIA[0-9A-Z]{16}', rb'-----BEGIN (?:RSA |OPENSSH |EC )?PRIVATE KEY-----')]
for p in paths:
    f = Path(p)
    if any(x in f.parts for x in ('env', '.venv', 'site-packages', 'prompts')):
        errors.append(p + ': environment/prompt included')
    if p.startswith('evidence/') and f.suffix in ('.html', '.xml', '.txt'):
        errors.append(p + ': journal full text included')
    raw = subprocess.check_output(['git', 'show', ':' + p]) if a.staged else f.read_bytes()
    if len(raw) >= 100_000_000:
        errors.append(p + ': file exceeds ordinary Git size policy')
    if any(r.search(raw) for r in patterns):
        errors.append(p + ': potential credential; value withheld')
    if p.endswith('.hessian.npy'):
        counts['hessians'] += 1
    if p.endswith('.opt.xyz'):
        lines = raw.decode().splitlines()
        try:
            n = int(lines[0]); assert len(lines[2:]) == n
            for line in lines[2:]:
                parts = line.split(); assert len(parts) == 4
                assert all(__import__('math').isfinite(float(v)) for v in parts[1:])
            meta_path = p[:-4] + '.json'
            if meta_path in paths:
                mraw = subprocess.check_output(['git', 'show', ':' + meta_path]) if a.staged else Path(meta_path).read_bytes()
                m = json.loads(mraw)
                assert len(m['labels']) == n
                assert all(isinstance(i, int) and 0 <= i < n for i in m['frozen'])
                assert len(set(m['frozen'])) == len(m['frozen'])
                if m.get('freqs_cm1') is not None and p[:-8] + '.hessian.npy' not in paths:
                    warnings.append(p + ': frequency metadata lacks same-prefix Hessian; do not auto-certify')
            else:
                warnings.append(p + ': missing adjacent metadata')
            counts['optimized_geometries'] += 1
        except (ValueError, KeyError, AssertionError, IndexError) as e:
            errors.append(p + ': malformed geometry/metadata ' + str(e))
print(json.dumps({'files': len(paths), **counts, 'errors': errors,
                  'warnings': warnings}, indent=2))
raise SystemExit(bool(errors))
