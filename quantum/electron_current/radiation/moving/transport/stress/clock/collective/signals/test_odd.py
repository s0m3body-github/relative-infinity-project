"""An exchange symmetry is weaker than excluding an oriented environment."""
import unittest
import numpy as np
from . import odd


class DoubletProtection(unittest.TestCase):
    def test_derivative_cost(self):
        for n in (1, 2, 3):
            charge = np.arange(n+4, dtype=float)[None, :]
            even, delta = odd.split(charge)
            np.testing.assert_allclose(even+delta, charge, atol=1e-14)
            np.testing.assert_allclose(delta.sum(axis=1), 0., atol=1e-14)
            np.testing.assert_allclose(even@delta.T, 0., atol=1e-13)

    def test_resolved_threshold(self):
        a = odd.radius(np.array([[1., 0., 0.]]), np.array([[1., 0., 4.]]))
        self.assertAlmostEqual(a, .05)
        self.assertEqual(odd.radius(np.array([[1., 0., 0.]]), np.array([[2., 0., 0.]])), 0.)

    def test_free_and_small_gap(self):
        for kind in ("local", "internal"):
            row = odd.trial(kind, 3, "tiny", "fine")
            data = row["results"]["30-8"]
            self.assertLess(data["samples"]["eta"]["ratio"], .01)
            self.assertGreater(data["samples"]["unit"]["ratio"], 1.)
            self.assertLess(data["radius"], .1)
            self.assertFalse(row["flags"])
