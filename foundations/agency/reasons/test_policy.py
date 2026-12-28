"""An outcome-blind optimizer must use measured returns."""
import unittest
import numpy as np
from . import policy as p


class Contracts(unittest.TestCase):
    def test_supply(self):
        for r in range(2):
            for t in range(2):
                for f in range(2):
                    for u in range(2):
                        self.assertEqual(p.REPORT[r, t, f, u], u & (r ^ (f & t)))
                        self.assertEqual(p.DEPOSIT[r, t, f, u], u & (f == t))

    def test_baseline(self):
        fixed = p.expected(None, 0)
        self.assertEqual(fixed, (np.arange(1, 9)*7/16).tolist())
        # Perfect static line conditioned on choice, fixed policy.
        self.assertEqual(p.service(None, 0, 0), (np.arange(1,9)*7/8).tolist())
        self.assertEqual(p.service(None, 1, 0), [0]*8)

    def test_program_can_represent_optimum(self):
        table = sum((line if hit or seen else 1-line) << (line+2*hit+4*seen)
                    for line in (0,1) for hit in (0,1) for seen in (0,1))
        self.assertAlmostEqual(p.expected(table, 0)[1], 7/16+7/8*(1-1/16))
        self.assertAlmostEqual(p.expected(table, 0)[2], 7/16+2*7/8*(1-1/16))

    def test_frozen_value(self):
        sample = p.evaluate(64, 999)
        self.assertFalse(sample["flags"])
        self.assertEqual(len(sample["contracts"]), 48)
