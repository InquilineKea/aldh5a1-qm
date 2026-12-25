"""Prepare a Michael scan from the connected, tail-restrained oxidation reactant.
Run from the repository root: env/bin/python qm/prepare_hne_michael.py
No geometry optimization is performed; calculated metadata is removed.
"""
from pathlib import Path
import numpy as np
from common import load, save, input_metadata

source = 'qm/hne/HOXc.rev.opt.xyz'
boundary = 'qm/hne/HOXc.TS.opt.xyz'
target = 'qm/hne/HMc.start.xyz'
at, meta = load(source)
ts, tm = load(boundary)
if meta.get('converged') is not True:
    raise SystemExit('Oxidation reactant must be optimized first')
for key in ('labels', 'charge', 'frozen'):
    if meta[key] != tm[key]:
        raise SystemExit('Mismatched oxidation boundary: ' + key)
if [s for s, _ in at] != [s for s, _ in ts]:
    raise SystemExit('Mismatched elements')
if any(Path(target.replace('.xyz', ext)).exists() for ext in ('.xyz', '.json')):
    raise SystemExit('Refusing to overwrite the existing scan seed')
drift = max(float(np.linalg.norm(at[i][1] - ts[i][1])) for i in meta['frozen'])
if drift > .005:
    raise SystemExit('Frozen coordinates differ by more than 0.005 Angstrom')
for i in meta['frozen']:
    at[i] = (at[i][0], ts[i][1].copy())
m = input_metadata(meta)
m.update(source=source, status='modelled_starting_guess',
         state='HNE noncovalent reactant; inward Cys340 S-C3 scan seed',
         extension_note='Frozen coordinates snapped to the oxidation saddle boundary, including C9; not a new minimum',
         boundary_source=boundary, frozen_snap_max_A=drift)
save(target, at, m, 'MODELLED matched-boundary HNE Michael scan seed; not optimized')
print(target, 'maximum boundary adjustment (Angstrom):', drift)
