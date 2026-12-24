import unittest
import numpy as np
from . import stanford_certificate as s
from foundations.five_dimensional_model.clock_and_fall.ring.timing import sensitivity
from foundations.five_dimensional_model.clock_and_fall.ring import phase


class GeometryCertificate(unittest.TestCase):
    def test_strips_cover_both_smooth_branches_and_one_offset_fits_all_channels(self):
        edges = s.edges()
        self.assertEqual(len(edges), 257)
        self.assertEqual(edges[0], 0)
        self.assertEqual(edges[-1], phase.T)
        self.assertIn(26 * phase.RECOIL / phase.GRAVITY, edges)
        x = -0.003
        apex = 0.014
        at = s.potential_table(x)
        pred = s.predict(at, apex)
        for (height, channel), value in zip(s.TARGETS, pred, strict=True):
            known = sensitivity.prediction(height, x, apex - phase.APEX_DELAY, 128, 16)[
                channel
            ]
            self.assertLess(abs(known - value), 1e-6)
        self.assertGreater(s.lebesgue(7), 1)
