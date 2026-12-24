"""Rescore integrated and normalized light together, including held-out beam pairs."""

import unittest
import numpy as np
from . import kinetic_light as kl


class Light(unittest.TestCase):
    def test_combine(self):
        x = np.ones((2, 3, 2, 106, 2))
        x[0, ..., 96, :] = [1.0, 2.0]
        x[1, ..., 96, :] = [2.0, 6.0]
        y = kl.pooled(np.array([1, 4]), x, [(1, 0.25), (4, 0.75)])
        self.assertAlmostEqual(y[0, 0, 96, 0] / y[0, 0, 96, 1], 1.75 / 5)
        with self.assertRaises(ValueError):
            kl.pooled(np.array([1, 4]), x, [(2, 1.0)])

    def test_receipt(self):
        import json

        p = kl.ds.sw.RECORD.with_name("hydrogen-kinetic-light.json")
        if not p.exists():
            self.skipTest("Needs archived node runs")
        receipt = json.loads(p.read_bytes())
        self.assertEqual(receipt["panel"], kl.sha(p.with_name("hydrogen-kinetic.json")))
        cases = receipt["mixtures"]
        self.assertEqual(len(cases["joint-Q-stable"]["edges"]), 23)
        self.assertLess(cases["joint-Q-stable"]["maximum"], -0.005)
        self.assertTrue(
            all(w in (0.0, 0.01, 0.025) for w, *_ in cases["joint-Q-stable"]["edges"])
        )
        for key in ("joint-Q", "normalized-and-Q", "normalized-and-ratios", "split-54"):
            x = cases[key]
            self.assertLessEqual(max(abs(y) for y in x["signed"]), 1.0)
            a = np.asarray(x["angular"])
            s = kl.ds.et.signed(kl.km.ROWS, a[..., 0] / a[..., 1])
            np.testing.assert_array_equal(
                (abs(s[..., kl.km.ALL]) <= 1).sum(axis=-1), x["passes"]
            )
        self.assertLess(cases["normalized-and-populations"]["maximum"], 0.0)
