"""An equality constraint must respect the original energy norm."""
import unittest
import numpy as np
from . import doublet as d


class SharedDoublet(unittest.TestCase):
    def test_constant_direction_and_cost(self):
        for n in (1, 2, 3):
            one = np.ones(n+4)
            for tag in d.TAGS:
                u = d.basis(n, tag)
                self.assertEqual(u.shape, (n+4, n+4-d.TAGS.index(tag).bit_count()))
                np.testing.assert_allclose(u.T@u, np.eye(u.shape[1]), atol=1e-14)
                np.testing.assert_allclose(u@u.T@one, one, atol=1e-14)

    def test_recover_parent_and_both_limits(self):
        for kind in ("local", "internal"):
            row = d.trial(kind, 3, "base", "fine")
            self.assertLess(row["parent"], 1e-7)
            self.assertLess(row["variants"]["both"]["samples"]["30-8"]["ratio"], .01)
            self.assertGreater(row["variants"]["free"]["samples"]["30-8"]["ratio"], .01)
            self.assertLess(row["check"], .001)

    def test_unknown_constraint(self):
        with self.assertRaises(ValueError):
            d.basis(2, "calibrate")
