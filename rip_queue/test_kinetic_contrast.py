"""Small signed upper bound with an independently evaluated feasible lottery."""

import unittest
import numpy as np
from . import kinetic_contrast as kc


class Contrast(unittest.TestCase):
    def test_limit(self):
        # The first point gives 4/5 but misses the extra constraint.
        # With one part of each we reach 5/9 exactly.
        p = np.array([4.0, 1.0, 0.0])
        q = np.array([5.0, 4.0, 1.0])
        b = np.array([[-1.0], [1.0], [0.2]])
        r = kc.bound(p, q, b)
        self.assertAlmostEqual(r["upper"], 5 / 9)
        self.assertAlmostEqual(r["attained"], 5 / 9)
        self.assertAlmostEqual(r["weights"][0][1], 0.5)
        self.assertLessEqual(max((p + b @ r["multipliers"]) / q), r["upper"] + 1e-12)

    def test_zero_effect(self):
        p = np.array([0.6, 0.7, 0.8])
        q = np.ones(3)
        b = np.array([[1.0, -1.0], [2.0, 2.0], [0.0, 1.0]])
        self.assertAlmostEqual(kc.bound(p, q, b)["attained"], 0.8)

    def test_archived_upper(self):
        import json

        p = kc.km.ds.sw.RECORD.with_name("hydrogen-kinetic-contrast.json")
        if not p.exists():
            self.skipTest("Needs archived mixture constraints")
        x = json.loads(p.read_bytes())
        for key, b in x["bounds"].items():
            if key.startswith("drop-"):
                self.assertGreater(b["attained"], 0.413)
            else:
                self.assertLess(b["upper"], 0.413)
            self.assertLess(abs(b["upper"] - b["attained"]), 1e-8)
            self.assertTrue(all(y >= 0 for y in b["multipliers"]))
            self.assertEqual(len(b["multipliers"]), len(b["edges"]))
            counts = np.array(b["counts"])
            target = int(b["target"] == 36)
            self.assertAlmostEqual(
                counts[target, 96, 0] / counts[target, 96, 1], b["attained"]
            )
            for n, i, s in b["edges"]:
                r = kc.km.ROWS[i]
                num, den = counts[int(n == 36), i]
                self.assertGreaterEqual(
                    (num - r[s] * den) * (1 if s == "lower" else -1), -1e-9
                )
