"""Adverse controls for an extended mechanical source."""
import unittest
import numpy as np
from . import chain as m


class LocalSupport(unittest.TestCase):
    def test_force_pairs_and_free_ends(self):
        s = m.Chain("internal", "free", 0, 8)
        self.assertLess(s.number, 1e-12)
        self.assertLess(s.asymmetry, 1e-11)
        self.assertGreater(s.floor, .25)
        self.assertLess(s.residual(), 1e-9)
        self.assertGreater(s.residual("uniform"), 1e-8)
        self.assertGreater(s.residual("detuned"), .01)
        self.assertAlmostEqual(s.energy(s.mode, s.mode), s.omega**2/2)
        self.assertTrue(np.all(s.spring > 0))

    def test_leaks(self):
        a = m.Chain("local", "shared", 1, 8)
        rows = [a.evolve(mode) for mode in m.MODES]
        for row in rows:
            self.assertLess(row["defect"], 1e-8)
            self.assertAlmostEqual(row["work"], m.ENERGY, places=12)
        self.assertLess(rows[0]["leak"], 1e-6)
        self.assertGreater(rows[1]["leak"], rows[0]["leak"])
        self.assertGreater(rows[2]["leak"], .01)
