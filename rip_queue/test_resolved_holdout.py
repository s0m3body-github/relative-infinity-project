"""Fresh energy pairs use the pre-existing mixture weights and measurement widths."""

import unittest
import json
from . import resolved_holdout as rh


class Holdout(unittest.TestCase):
    def test_locked(self):
        a, b = rh.freeze()
        self.assertEqual(len(a["resolved-angles-both"]), 22)
        self.assertEqual(len(a["all-both"]), 29)
        self.assertEqual(len(a["resolved-medium"]), 23)
        self.assertEqual(set(i for t in a.values() for i, w in t), set(b))
        for t in a.values():
            self.assertAlmostEqual(sum(w for i, w in t), 1.0)

    def test_wide_pair(self):
        z = json.loads((rh.ROOT / "hydrogen-resolved-holdout.json").read_bytes())
        self.assertEqual(z["spin"], rh.sha(rh.SPIN))
        self.assertEqual(z["middle"], rh.sha(rh.MID))
        self.assertLess(z["delta"], 2e-9)
        self.assertEqual(z["width"], 0.1)
        for k, t in z["cases"].items():
            signed = t["folded"]["signed"]
            self.assertLess(signed[68], -1.0)
            self.assertGreater(signed[43], 1.0)
            if k.startswith("resolved-angles-both"):
                self.assertLess(abs(signed[96]), 1.0)
