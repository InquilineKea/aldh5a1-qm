"""Offline regression checks for extension reporting; no QM dependencies."""
import json
from pathlib import Path
import tempfile
import unittest
from collect_extensions import check_boundary, read_state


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


if __name__ == '__main__':
    unittest.main()
