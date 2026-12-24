"""Compare complete targets and keep hybrid scores separate."""

import unittest
import numpy as np
from . import radial_summary as t


class Summary(unittest.TestCase):
    def test_matched(self):
        doc, data = t.r.load("H", 4)
        control = t.score(doc)
        self.assertEqual(control["missed"], [61])
        self.assertEqual(control["adjusted"], 20)
        self.assertTrue(control["native"])
        self.assertEqual(control["absolute"]["support"], "gap")
        y = t.changes((doc, data), (doc, data))
        self.assertAlmostEqual(np.max(abs(y["parts"])), 0.0)
        x = t.changes(t.r.load("H", 0), (doc, data))
        self.assertGreater(x["total"], 0)
        self.assertAlmostEqual(sum(x["spin"]), x["total"], places=11)
        self.assertAlmostEqual(sum(x["layer"]), x["total"], places=11)
        self.assertAlmostEqual(sum(x["waves"]), x["total"], places=11)
        with self.assertRaises(ValueError):
            t.changes(t.r.load("A", 0), (doc, data))
