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
                geometry_scf_converged=m.get('scf_converged'),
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



def relay_contacts(tag):
    if not Path(tag + '.opt.json').exists():
        return None
    m = json.loads(Path(tag + '.opt.json').read_text())
    atoms = read_xyz(tag)
    distance = lambda i, j: math.dist(atoms[i][1], atoms[j][1])
    rows = []
    for move in m['proton_relay']:
        d, h, a = (move[k] for k in ('donor', 'h', 'acceptor'))
        dh, ah, da = distance(d, h), distance(a, h), distance(d, a)
        rows.append(dict(donor=m['labels'][d], hydrogen=m['labels'][h],
                         acceptor=m['labels'][a], donor_H_A=dh, acceptor_H_A=ah,
                         donor_acceptor_A=da,
                         donor_bond_retained=abs(dh - move['reactant_bond']) <= .3,
                         acceptor_bond_retained=abs(ah - move['product_bond']) <= .3))
    return dict(contacts=rows,
                donor_bonds_retained=bool(rows) and all(r['donor_bond_retained'] for r in rows),
                acceptor_bonds_retained=bool(rows) and all(r['acceptor_bond_retained'] for r in rows),
                reactant_bridge_retained=bool(rows) and all(
                    r['donor_bond_retained'] and r['donor_acceptor_A'] <= 3.8 for r in rows))


def relay_pair(reactant, product):
    tags = (reactant, product)
    states = [dict(read_state(t), relay_geometry=relay_contacts(t)) for t in tags]
    boundary = check_boundary(tags)
    result = dict(states=states, boundary=boundary, delta_E_kcal_mol=None,
                  comparison_status='not_comparable')
    if not boundary['matched']:
        result['reason'] = boundary.get('reason', 'frozen-coordinate mismatch')
        return result
    meta = [json.loads(Path(t + '.opt.json').read_text()) for t in tags]
    method = ('xc', 'basis', 'eps')
    if any(k not in m for m in meta for k in method) or any(
            meta[0][k] != meta[1][k] for k in method):
        result['reason'] = 'missing or mismatched method'
    elif meta[0].get('proton_relay') != meta[1].get('proton_relay'):
        result['reason'] = 'mismatched proton ledger'
    elif any(m.get('distance_constraints') for m in meta):
        result['reason'] = 'endpoint still has distance constraints'
    elif not all(m.get('converged') is True and m.get('scf_converged') is True for m in meta):
        result['reason'] = 'geometry or SCF unconverged'
    elif not (states[0]['relay_geometry']['donor_bonds_retained'] and
              states[1]['relay_geometry']['acceptor_bonds_retained']):
        result['reason'] = 'intended protonation not retained'
    elif not all(isinstance(m.get('energy'), (float, int)) and math.isfinite(m['energy']) for m in meta):
        result['reason'] = 'missing or nonfinite energy'
    else:
        result['delta_E_kcal_mol'] = (meta[1]['energy'] - meta[0]['energy']) * KCAL
        result['comparison_status'] = 'electronic_endpoint_difference_only'
        result['method'] = {k: meta[0][k] for k in method}
    return result


def collect_relays():
    pairs = {}
    for name in ('cys_relay', 'hne_c2_relay', 'acr_c2_relay', 'product_relay'):
        base = 'qm/extensions/' + name
        product = base + ('.Pcont' if Path(base + '.Pcont.opt.json').exists() else '.P')
        pair = relay_pair(base + '.R', product)
        pair['all_endpoint_attempts'] = [read_state(str(p)[:-9]) for p in
            sorted(Path('qm/extensions').glob(name + '.*.opt.json'))
            if p.name[len(name) + 1:].startswith(('R.', 'P.', 'Pcont.'))]
        pairs[name] = pair
    return dict(scope='Modelled water-relay endpoints, not validated paths or minima',
                pairs=pairs, cautions=[
                    'Bond-distance checks do not certify full chemical connectivity.',
                    'Missing Hessians mean no frequency-confirmed minima or free energies.',
                    'Electronic endpoint differences are not forward or reverse barriers.',
                    'Water loss or rearrangement may disconnect a nominal relay.',
                    'No irreversible inhibition or product-release rate is established.'])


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
    (out / 'relay_endpoints.json').write_text(json.dumps(collect_relays(), indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
