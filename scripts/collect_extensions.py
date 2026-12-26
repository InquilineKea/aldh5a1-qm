"""Summarize extension outputs without certifying transition states.
Run from the repository root: python3 scripts/collect_extensions.py [--output-dir DIR]
Missing files/frequencies remain explicit. Energies are cluster-model differences.
"""
import argparse
import csv
import json
import math
from pathlib import Path

KCAL = 627.5095
TAGS = ('qm/hne/HOXc.rev', 'qm/hne/HOXc.TS', 'qm/hne/HOXc.fwd')


def read_state(tag):
    path = Path(tag + '.opt.json')
    if not path.exists():
        return {'tag': tag, 'status': 'not_available'}
    m = json.loads(path.read_text())
    f = m.get('freqs_cm1')
    negatives = None if f is None else [v for v in f if v < 0]
    status = ('unconverged' if m.get('converged') is not True else
              'frequency_pending' if f is None else
              'ambiguous_multiple_negative_modes' if len(negatives) > 1 else
              'one_negative_mode' if negatives else
              'no_negative_modes')
    return dict(tag=tag, status=status, energy_Eh=m.get('energy'),
                geometry_converged=m.get('converged'),
                frequency_scf_converged=None if f is None else m.get('freq_scf_converged'),
                raw_negative_cm1=negatives, zpe_Eh=m.get('zpe'),
                gvib_correction_Eh=m.get('gcorr_vib'),
                hessian_present=Path(tag + '.hessian.npy').exists(),
                hessian_projection_source=m.get('hessian_projection_source'))


def read_xyz(tag):
    lines = Path(tag + '.opt.xyz').read_text().splitlines()
    n = int(lines[0]); atoms = [line.split() for line in lines[2:]]
    if len(atoms) != n:
        raise ValueError('Malformed XYZ: ' + tag)
    return [(row[0], [float(x) for x in row[1:]]) for row in atoms]


def check_boundary(tags):
    if any(not Path(t + '.opt.json').exists() for t in tags):
        return {'matched': False, 'reason': 'missing state'}
    meta = [json.loads(Path(t + '.opt.json').read_text()) for t in tags]
    atoms = [read_xyz(t) for t in tags]
    for m, a in zip(meta[1:], atoms[1:]):
        for key in ('charge', 'labels', 'frozen'):
            if m[key] != meta[0][key]:
                return {'matched': False, 'reason': 'mismatched ' + key}
        if m.get('spin', 0) != meta[0].get('spin', 0):
            return {'matched': False, 'reason': 'mismatched spin'}
        if [s for s, _ in a] != [s for s, _ in atoms[0]]:
            return {'matched': False, 'reason': 'mismatched elements'}
    drift = max((math.dist(a[i][1], b[i][1])
                 for a in atoms for b in atoms for i in meta[0]['frozen']), default=0.)
    return {'matched': drift <= .005, 'max_frozen_coordinate_difference_A': drift,
            'numerical_tolerance_A': .005, 'natoms': len(atoms[0]),
            'charge': meta[0]['charge'], 'n_frozen': len(meta[0]['frozen'])}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--output-dir', default='results')
    args = ap.parse_args(); out = Path(args.output_dir); out.mkdir(parents=True, exist_ok=True)
    states = [read_state(t) for t in TAGS]
    boundary = check_boundary(TAGS)
    ref = states[0]
    rows = []
    sp_path = Path('qm/sp_hne_ox.json')
    sp = json.loads(sp_path.read_text()) if sp_path.exists() else {}
    for state in states:
        row = {'state': state['tag'], 'status': state['status']}
        if boundary['matched'] and all(s.get('geometry_converged') is True for s in states):
            for field, output in [('energy_Eh', 'delta_E_kcal_mol'),
                                  ('zpe_Eh', 'delta_ZPE_kcal_mol'),
                                  ('gvib_correction_Eh', 'delta_Gvib_kcal_mol')]:
                a, b = state.get(field), ref.get(field)
                row[output] = None if a is None or b is None else (a - b) * KCAL
            for method, energy in sp.get(state['tag'] + '.opt.xyz', {}).items():
                r = sp.get(ref['tag'] + '.opt.xyz', {}).get(method)
                row[method] = None if energy is None or r is None else (energy - r) * KCAL
        rows.append(row)
    result = {
        'scope': 'HNE oxidation matched-boundary candidate; not a validated barrier or enzyme free energy',
        'reference': TAGS[0], 'boundary': boundary, 'states': states,
        'profile': rows,
        'cautions': [
            'Multiple negative modes preclude a clean first-order saddle claim.',
            'Endpoint relaxations are local connectivity checks, not a full IRC.',
            'ZPE/Gvib differences omit negative modes; Gvib uses a 100 cm^-1 floor.',
            'Gvib is vibrational-only, not a complete Gibbs free energy.',
            'Additional frozen C9 removes tail translation; it is a model assumption.',
            'No HNE oxidation/Michael selectivity is established.'],
    }
    (out / 'hne_oxidation_candidate.json').write_text(json.dumps(result, indent=2) + '\n')
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (out / 'hne_oxidation_candidate.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys, lineterminator='\n'); w.writeheader(); w.writerows(rows)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
