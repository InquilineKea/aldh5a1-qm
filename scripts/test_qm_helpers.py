"""CPU-only helper checks: env/bin/python scripts/test_qm_helpers.py."""
from pathlib import Path
import sys
import unittest

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'qm'))
import json
import tempfile

from common import analyze_hessian, gto, input_metadata, load, restart_frame

ROOT = Path(__file__).resolve().parents[1]


class HessianAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.mol = gto.M(atom='H 0 0 0; H 0 0 1', basis='sto-3g', verbose=0)
        self.hessian = np.diag([1., 1., 1., -.01, -.000001, .02])

    def test_counts_include_soft_negatives(self):
        f, _, info, mode, active = analyze_hessian(self.hessian, self.mol, [0])
        self.assertEqual(active, [1])
        self.assertEqual(mode.shape, (3,))
        self.assertEqual(info['n_negative_raw'], 2)
        self.assertEqual(info['n_imag'], 1)
        self.assertLess(f[0], -20.)
        self.assertTrue(-20. < f[1] < 0.)
        self.assertTrue(np.isfinite(info['gcorr_vib']))

    def test_bad_inputs_rejected(self):
        for H, frozen, T in [
            (np.eye(3), [0], 298.15),
            (np.full((6, 6), np.nan), [0], 298.15),
            (self.hessian, [0, 0], 298.15),
            (self.hessian, [-1], 298.15),
            (self.hessian, [2], 298.15),
            (self.hessian, [0, 1], 298.15),
            (self.hessian, [0], 0),
        ]:
            with self.subTest(frozen=frozen, T=T, shape=H.shape):
                with self.assertRaises(ValueError):
                    analyze_hessian(H, self.mol, frozen, T)

    def test_saved_hne_frequencies_reproduced(self):
        for prefix in ('HOX.TS', 'HOXc.TS'):
            tag = ROOT / 'qm/hne' / prefix
            if not Path(str(tag) + '.hessian.npy').exists():
                self.skipTest('HNE extension Hessians not present')
            at, m = load(str(tag) + '.opt.xyz')
            mol = gto.M(atom=[(s, tuple(x)) for s, x in at], basis='sto-3g',
                        charge=m['charge'], verbose=0)
            f, _, _, mode, active = analyze_hessian(
                np.load(str(tag) + '.hessian.npy', allow_pickle=False), mol, m['frozen'])
            np.testing.assert_allclose(f, m['freqs_cm1'], atol=1e-9, rtol=0)
            self.assertEqual(len(mode), len(active) * 3)

    def test_fresh_metadata_strips_computed_fields(self):
        m = {'labels': ['H'], 'charge': 0, 'frozen': [], 'energy': -1,
             'converged': True, 'freq_scf_converged': True, 'freqs_cm1': [1],
             'n_negative_raw': 0, 'imaginary_threshold_cm1': -20,
             'hessian_projection_source': {'tag': 'old'}}
        self.assertEqual(input_metadata(m), {'labels': ['H'], 'charge': 0, 'frozen': []})


class RelayInputTests(unittest.TestCase):
    def test_matched_endpoints_and_proton_ledger(self):
        for name in ('cys_relay', 'hne_c2_relay', 'acr_c2_relay', 'product_relay'):
            with self.subTest(model=name):
                a, m = load(str(ROOT / 'qm/extensions' / (name + '.R.xyz')))
                b, n = load(str(ROOT / 'qm/extensions' / (name + '.P.xyz')))
                for key in ('labels', 'charge', 'frozen'):
                    self.assertEqual(m[key], n[key])
                self.assertEqual([s for s, _ in a], [s for s, _ in b])
                for i in m['frozen']:
                    np.testing.assert_array_equal(a[i][1], b[i][1])
                moved = {v['h'] for v in m['proton_relay']}
                for i in set(range(len(a))) - moved:
                    np.testing.assert_array_equal(a[i][1], b[i][1])
                for v in m['proton_relay']:
                    self.assertEqual(a[v['h']][0], 'H')
                    self.assertAlmostEqual(np.linalg.norm(a[v['donor']][1] - a[v['h']][1]), v['reactant_bond'], places=6)
                    self.assertAlmostEqual(np.linalg.norm(b[v['acceptor']][1] - b[v['h']][1]), v['product_bond'], places=6)
                for atoms in (a, b):
                    xyz = np.array([x for _, x in atoms])
                    distances = np.linalg.norm(xyz[:, None] - xyz[None, :], axis=2)
                    np.fill_diagonal(distances, np.inf)
                    self.assertGreater(distances.min(), .8)


class RestartFrameTests(unittest.TestCase):
    def test_last_complete_frame_with_frozen_atoms_reset(self):
        with tempfile.TemporaryDirectory() as d:
            inp, traj, out = (str(Path(d) / n) for n in ('a.xyz', 'a_optim.xyz', 'a.resume.xyz'))
            Path(inp).write_text('3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n')
            Path(inp[:-4] + '.json').write_text(json.dumps(
                {'labels': ['O', 'H1', 'H2'], 'charge': 0, 'frozen': [0], 'energy': -1}))
            frame = '3\nIteration %d\nO 0.01 0 0\nH 0 0 %s\nH 0 1 0\n'
            Path(traj).write_text(frame % (0, '1.1') + frame % (1, '1.2') + '3\nIteration 2\nO 0.02 0')
            self.assertEqual(restart_frame(inp, traj, out), 2)
            at, m = load(out)
            np.testing.assert_array_equal(at[0][1], [0, 0, 0])
            np.testing.assert_array_equal(at[1][1], [0, 0, 1.2])
            self.assertNotIn('energy', m)
            self.assertEqual(m['frozen'], [0])
            # Last row of a full-length frame cut mid-number: fall back one frame.
            Path(traj).write_text(frame % (0, '1.1') + (frame % (1, '1.2'))[:-3])
            self.assertEqual(restart_frame(inp, traj, out), 1)
            np.testing.assert_array_equal(load(out)[0][1][1], [0, 0, 1.1])
            Path(traj).write_text(frame.replace('O 0.01', 'N 0.01') % (0, '1.1'))
            with self.assertRaises(ValueError):
                restart_frame(inp, traj, out)
            Path(traj).write_text('3\nIteration 0\nO 0 0 0\n')
            with self.assertRaises(ValueError):
                restart_frame(inp, traj, out)


if __name__ == '__main__':
    unittest.main()
