"""Frozen training, host coverage and endpoint checks."""

import unittest

from . import pattern_sweep as sweep
from .pattern_exchange import Law


class Campaign(unittest.TestCase):
    def test_training_optima_keep_nonnegative_branch(self):
        for optimal in (-0.12435, 0.09121, -1.0, 1.0, 0.0):
            signed, positive = sweep.minima(
                lambda x, optimal=optimal: (x - optimal) ** 2
            )
            self.assertAlmostEqual(signed[1], optimal, places=7)
            self.assertAlmostEqual(positive[1], max(0.0, optimal), places=7)
        signed, positive = sweep.minima(lambda x: (x + 0.001) ** 2)
        self.assertAlmostEqual(signed[1], -0.001)
        self.assertEqual(positive[1], 0)

    def test_coverage(self):
        jobs = [i for shard in range(5) for i in sweep.indices(shard)]
        self.assertEqual(sorted(jobs), list(range(1332)))
        self.assertEqual(len(set(jobs)), 1332)

    def test_original_dipole(self):
        if not sweep.LOCAL.is_dir():
            self.skipTest("Remote wave archive needed")
        model = sweep.Model(sweep.LOCAL)
        law = Law("core", 0, 0, 1, "dipole", "shared")
        fit = model.fit(law)
        self.assertAlmostEqual(fit["signed"][1], 0.04603789, places=6)
        self.assertEqual(fit["signed"], fit["positive"])
        result = model.predict(law, fit["signed"][1], details=True)
        self.assertEqual(len(result["beams"]), 34)
        for key, b in result["beams"].items():
            ref = model.data["beams"][key]["scores"]["core-dipole"]
            if "prediction" in ref:
                for x, y in zip(b["prediction"], ref["prediction"], strict=True):
                    self.assertAlmostEqual(x, y, places=6)
            else:
                self.assertAlmostEqual(b["asymmetry"], ref["asymmetry"], places=7)
        self.assertAlmostEqual(result["bracket"]["asymmetry"], 0.2393609269, places=6)
