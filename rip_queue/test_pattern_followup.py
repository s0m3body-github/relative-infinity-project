"""Finite energy tests accumulate counts from independent incident waves."""

import unittest

import numpy as np

from . import pattern_followup as pf


class Followup(unittest.TestCase):
    def test_reverse_energy_and_denominators(self):
        rows = [{"priority": True, "lower": 0.1, "upper": 2.0, "observed": 1.0}]
        a, b, c = [
            {"counts": [[v, w]]} for v, w in [(1.0, 4.0), (1.0, 1.0), (3.0, 5.0)]
        ]
        for x, y in [(a, c), (c, a)]:
            v = pf.triplet(rows, x, b, y)
            self.assertAlmostEqual(v["prediction"][0], 6 / 11)
            self.assertAlmostEqual(v["signed"][0], (6 / 11 - 1) / 0.9)

    def test_off_energy_bare(self):
        if not (pf.pool.sw.LOCAL.parent / "beam").is_dir():
            self.skipTest("Stored beam data needed")
        model = pf.pool.sw.Model(pf.pool.sw.LOCAL)
        extra = pf.Path("build/brain-compute/pattern-4d14c8c/extra")
        if not all(
            (extra / pf.pool.sw.ar.a.name(34, 54.375, j)).is_file()
            for j in range(3, 13)
        ):
            self.skipTest("Extra packets needed")
        result = pf.pool.replay(
            model, extra, "34-54.4", [(64, 0, 1.0), (64, 1, 1.0)], -0.025, wide=False
        )
        self.assertEqual(len(result["prediction"]), 106)
        self.assertTrue(np.all(np.isfinite(result["prediction"])))
        self.assertLess(result["integral_change"], 1e-8)
