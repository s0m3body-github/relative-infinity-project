"""Reapply a single fitted distribution across all detectors and targets."""

import unittest
import numpy as np
from . import geometry_transfer as gt


class Transfer(unittest.TestCase):
    def test_expand(self):
        mix = [(39072, 0.1), (gt.g.STRIDE + 39072, 0.9)]
        m = gt.expand(mix)
        self.assertAlmostEqual(m[39072, 0.0], 0.55)
        self.assertAlmostEqual(m[39072, -1 / 256], 0.225)
        self.assertAlmostEqual(sum(m.values()), 1.0)
        with self.assertRaises(ValueError):
            gt.expand([(39072, 0.5)])
        with self.assertRaises(ValueError):
            gt.expand([(39072, -1.0), (12, 2.0)])

    def test_original_order(self):
        z = {t[:3]: j for j, t in enumerate(gt.pr.columns())}
        t = {"full_signed": list(range(len(z))), "signed": []}
        np.testing.assert_array_equal(gt.original(t), [z[k] for k in gt.gp.labels()])
