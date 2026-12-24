import unittest
import numpy as np
from .matrix_search import couplings
from .withheld_wave import training_rows, FREE, expand, target_models


class WithheldWave(unittest.TestCase):
    def test_only_the_singlet_p_matrix_changes(self):
        initial = np.zeros(11)
        p = expand(initial, FREE["singlet-p"], [[1,2,3]])
        for j in (0,1,2):
            k = couplings("spin-matrix", p, j)[0]
            self.assertFalse(np.any(k[1]))
            if j == 1:
                np.testing.assert_array_equal(k[0], [[1,3],[3,2]])
            else:
                self.assertFalse(np.any(k[0]))

    def test_detector_split_omits_every_backward_entry(self):
        rows = [dict(panel=ch, angle=ang, channel=ch) for ang in (60,140)
                for ch in ("two_s","lam","real")]
        d = dict(rows=rows, energy=54.4)
        for panel in ("yields","polarization","joint","other-beams"):
            used = training_rows(d, panel)
            self.assertTrue(all(r["angle"] != 140 for r in used))
        self.assertEqual(training_rows(d,"other-beams"), [])
        self.assertEqual([r["channel"] for r in training_rows(d,"yields")], ["two_s"])
        self.assertEqual([r["channel"] for r in training_rows(d,"polarization")], ["lam","real"])
        self.assertEqual(len(training_rows(d,"joint")),3)
        self.assertNotIn("angular",target_models("core"))
