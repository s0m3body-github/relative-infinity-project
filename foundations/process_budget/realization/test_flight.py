"""Checks declared before the new propagation."""
import unittest
from . import field


class Propagation(unittest.TestCase):
    def test_composition(self):
        for scheme in ("second", "fourth"):
            field.validate_steps(field.STEPS[scheme], scheme)
        with self.assertRaises(ValueError):
            field.validate_steps([1, 1, -2, 1, 1], "fourth")

    def test_plane_and_reflection(self):
        row = field.trial("fourth", 15, 26, 6)
        self.assertFalse(row["flags"])
        self.assertAlmostEqual(row["initial"], 2.4, places=11)
        self.assertLess(row["symmetry"], 1e-10)
        self.assertGreater(row["snapshots"][-1]["right"][0], 0.)

    def test_grid_contract(self):
        with self.assertRaises(ValueError):
            field.trial("fourth", 15, 26, 1)
        with self.assertRaises(ValueError):
            field.trial("fourth", 15, 30, 0)
