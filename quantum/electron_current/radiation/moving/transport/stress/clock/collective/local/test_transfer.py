"""A common drive cannot be renormalized after seeing the target."""
import unittest
import numpy as np
from . import transfer as t


class Join(unittest.TestCase):
    def test_scale_and_error(self):
        a = t.launch("local", "shared", 0, 8)
        b = t.launch("internal", "free", 1, 8)
        self.assertAlmostEqual(a["work"], t.ENERGY, places=12)
        self.assertEqual(a["setting"], b["setting"])
        self.assertGreater(abs(a["work"]-b["work"]), 1e-12)
        self.assertLess(b["defect"], 1e-8)
        self.assertNotIn("fraction", b)

    def test_both_exposed(self):
        z = t.launch("local", "shared", 1, 8)
        r = t.measure(z, 2, 576)
        mat = t.f.c.material("local", "shared", 1)
        j, = np.flatnonzero(mat["mu"] == 0.)
        # A uniform fractional common field multiplies BOTH receiving
        # energies. The remaining strength is the emitter's mass.
        self.assertAlmostEqual(r["mechanical"]["weights"][j], mat["mass"])
        self.assertAlmostEqual(r["mechanical"]["splitting"][j], mat["mass"])
        self.assertLess(r["joint"][-1], 0.)
        self.assertLess(r["common_error"], 1e-5)
        self.assertLess(max(abs(np.subtract(r["joint"], r["diagonal"]))), 1e-6)
