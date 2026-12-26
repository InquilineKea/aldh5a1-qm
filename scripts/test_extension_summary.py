"""Offline regression checks for extension reporting; no QM dependencies."""
import json
from pathlib import Path
import tempfile
import unittest
from collect_extensions import check_boundary, read_state, relay_contacts, relay_pair


class ExtensionSummaryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tags = [str(Path(self.tmp.name) / name) for name in ('R', 'TS')]
        self.meta = {'charge': 0, 'labels': ['H', 'H'], 'frozen': [0],
                     'converged': True, 'energy': -1.}
        for tag in self.tags:
            Path(tag + '.opt.json').write_text(json.dumps(self.meta))
            Path(tag + '.opt.xyz').write_text('2\nseed\nH 0 0 0\nH 0 0 1\n')

    def test_missing_frequencies_do_not_inherit_scf_claim(self):
        m = dict(self.meta, freq_scf_converged=True)
        Path(self.tags[0] + '.opt.json').write_text(json.dumps(m))
        row = read_state(self.tags[0])
        self.assertEqual(row['status'], 'frequency_pending')
        self.assertIsNone(row['frequency_scf_converged'])
        self.assertIsNone(row['raw_negative_cm1'])

    def test_soft_negative_is_not_silently_discarded(self):
        m = dict(self.meta, freqs_cm1=[-1100., -5., 30.])
        Path(self.tags[1] + '.opt.json').write_text(json.dumps(m))
        row = read_state(self.tags[1])
        self.assertEqual(row['status'], 'ambiguous_multiple_negative_modes')
        self.assertEqual(row['raw_negative_cm1'], [-1100., -5.])

    def test_charge_and_boundary_mismatch(self):
        self.assertTrue(check_boundary(self.tags)['matched'])
        Path(self.tags[1] + '.opt.json').write_text(json.dumps(dict(self.meta, charge=1)))
        self.assertFalse(check_boundary(self.tags)['matched'])
        Path(self.tags[1] + '.opt.json').write_text(json.dumps(self.meta))
        Path(self.tags[1] + '.opt.xyz').write_text('2\nseed\nH .01 0 0\nH 0 0 1\n')
        self.assertFalse(check_boundary(self.tags)['matched'])

    def test_missing_state_is_explicit(self):
        missing = str(Path(self.tmp.name) / 'absent')
        self.assertEqual(read_state(missing)['status'], 'not_available')
        self.assertFalse(check_boundary([missing])['matched'])



class RelaySummaryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tags = [str(Path(self.tmp.name) / name) for name in ('R', 'P')]
        self.meta = dict(charge=0, labels=['donor', 'hydrogen', 'acceptor'], frozen=[0, 2],
                         converged=True, scf_converged=True, energy=-1., xc='b3lyp-d3bj',
                         basis='def2-svp', eps=4., distance_constraints=[], proton_relay=[
                             dict(donor=0, h=1, acceptor=2, reactant_bond=.98, product_bond=1.1)])
        for tag, h in zip(self.tags, (1., 1.9)):
            Path(tag + '.opt.json').write_text(json.dumps(self.meta))
            Path(tag + '.opt.xyz').write_text(f'3\nseed\nO 0 0 0\nH {h} 0 0\nC 3 0 0\n')

    def test_matched_pair_is_only_an_endpoint_difference(self):
        pair = relay_pair(*self.tags)
        self.assertEqual(pair['comparison_status'], 'electronic_endpoint_difference_only')
        self.assertEqual(pair['delta_E_kcal_mol'], 0.)
        self.assertTrue(pair['states'][0]['relay_geometry']['reactant_bridge_retained'])
        self.assertTrue(pair['states'][1]['relay_geometry']['acceptor_bonds_retained'])
        self.assertEqual(pair['states'][1]['status'], 'frequency_pending')

    def test_failed_or_incompatible_pair_has_no_energy_comparison(self):
        for change in (dict(converged=False), dict(scf_converged=False), dict(xc='pbe0'),
                       dict(basis='def2-tzvp'), dict(eps=80.), dict(charge=1),
                       dict(distance_constraints=[[0, 1, 1.]]), dict(proton_relay=[]),
                       dict(energy=float('nan'))):
            with self.subTest(change=change):
                Path(self.tags[1] + '.opt.json').write_text(json.dumps(dict(self.meta, **change)))
                pair = relay_pair(*self.tags)
                self.assertEqual(pair['comparison_status'], 'not_comparable')
                self.assertIsNone(pair['delta_E_kcal_mol'])

    def test_untransferred_proton_blocks_comparison(self):
        Path(self.tags[1] + '.opt.xyz').write_text(Path(self.tags[0] + '.opt.xyz').read_text())
        self.assertEqual(relay_pair(*self.tags)['reason'], 'intended protonation not retained')

    def test_distant_acceptor_rejects_bridge_without_changing_protonation(self):
        Path(self.tags[0] + '.opt.xyz').write_text('3\nseed\nO 0 0 0\nH 1 0 0\nC 5 0 0\n')
        contacts = relay_contacts(self.tags[0])
        self.assertTrue(contacts['donor_bonds_retained'])
        self.assertFalse(contacts['reactant_bridge_retained'])


if __name__ == '__main__':
    unittest.main()
