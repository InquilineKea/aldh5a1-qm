"""Re-analyse an existing full Hessian with additional frozen atoms, without a new SCF.
Usage: python qm/reproject_freq.py SOURCE_TAG OUTPUT_TAG ATOM_LABEL [ATOM_LABEL ...]
The geometry and energy are unchanged; only the active vibrational subspace changes.
"""
import hashlib
from pathlib import Path
import sys
import numpy as np
from common import load, save, analyze_hessian, gto

source, target, *labels = sys.argv[1:]
at, m = load(source + '.opt.xyz')
if not labels or source == target:
    raise SystemExit('Supply a distinct output prefix and at least one atom label')
if m.get('converged') is not True or m.get('freq_scf_converged') is not True:
    raise SystemExit('Source must have converged geometry and frequency SCF')
for suffix in ('.opt.xyz', '.opt.json', '.hessian.npy'):
    if Path(target + suffix).exists():
        raise SystemExit('Refusing to overwrite existing result: ' + target + suffix)
frozen = set(m['frozen'])
for label in labels:
    if m['labels'].count(label) != 1:
        raise SystemExit('Label must identify exactly one atom: ' + label)
    frozen.add(m['labels'].index(label))
m['frozen'] = sorted(frozen)
H = np.load(source + '.hessian.npy', allow_pickle=False)
mol = gto.M(atom=[(s, tuple(x)) for s,x in at], basis='sto-3g', charge=m['charge'], spin=m.get('spin', 0), verbose=0)
fr, H, info, mode, act = analyze_hessian(H, mol, m['frozen'])
m.update(info)
m['freqs_cm1'] = fr.tolist()
m['imag_mode'] = mode.tolist()
m['hessian_projection_source'] = {
    'tag': source,
    'xyz_sha256': hashlib.sha256(Path(source + '.opt.xyz').read_bytes()).hexdigest(),
    'hessian_sha256': hashlib.sha256(Path(source + '.hessian.npy').read_bytes()).hexdigest(),
    'added_frozen_labels': labels,
    'new_electronic_calculation': False,
    'geometry_changed': False,
}
m.pop('freq_wall_s', None)
m['extension_note'] = 'Additional frozen atoms at their unchanged TS coordinates; source force convergence retained in the smaller active subspace.'
np.save(target + '.hessian.npy', H)
save(target + '.opt.xyz', at, m, 'Same geometry/energy; Hessian reprojected for additional frozen atoms')
print('Raw negative frequencies:', fr[fr<0].tolist())
print('ZPE and vibrational-only G correction, Eh:', m['zpe'], m['gcorr_vib'])
