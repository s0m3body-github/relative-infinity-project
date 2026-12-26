"""Finite matter rearrangement, with the energy of the support kept visible."""
import unittest
from . import flow


class MaterialFlow(unittest.TestCase):
    def test_action_and_positive_branch(self):
        for a in (8, 12):
            row = flow.trial("internal", "shared", 1, a, 48)
            self.assertFalse(row["flags"])
            self.assertLess(row["adverse"], 0)
            for record in row["trials"]:
                self.assertGreater(record["margin"], 0.)
                self.assertGreater(record["residual"], 1e-10)
                self.assertLess(record["joint"], 1e-12)

    def test_energy_in_space(self):
        row = flow.trial("local", "free", 0, 8, 96)
        self.assertAlmostEqual(row["colocated"], 0.)
        self.assertGreater(abs(row["spread"]), 1e-9)
        self.assertGreater(row["speed"], 0.)
        self.assertLess(row["trials"][-1]["drift"], 1e-10)
