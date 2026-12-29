"""Calibrate against tick labels and keep physical intervals distinct from ratios."""
import unittest
import numpy as np
from . import panel as p


class PanelTest(unittest.TestCase):
    def test_mask(self):
        for cutoff in p.COLORS.values():
            rgb = np.array([[255, 180, 180], [150, 70, 70], [225, 225, 225], [0, 0, 0]])
            self.assertEqual(p.ink(rgb, "single", cutoff).tolist(), [True, False, False, False])
            self.assertEqual(p.ink(rgb, "sequence", cutoff).tolist(), [False, True, False, False])

    def test_axes(self):
        self.assertAlmostEqual(p.ratio(25, 10, 40, (1.8, .9)), 1.35)
        self.assertAlmostEqual(p.ratio(25, 10, 40, (1.1, .6)), .85)

    def test_signs(self):
        # First and second are positions in time. Array rows distinguish the actual targets.
        np.testing.assert_allclose(p.differences([[1., .9], [2., 1.9]]), [1., 1.])
        self.assertEqual(p.differences([[1., 2.], [1., 2.]]), [0., 0.])
        self.assertEqual(p.differences([[2., 1.], [1., 2.]]), [-1., 1.])

    def test_line(self):
        rgb = np.full((600, 150, 3), 255, dtype=float)
        for x in range(20, 131):
            rgb[260+x, x] = [255, 180, 180]
        result = p.line(rgb, (20, 130), "single", 22, p.COLORS["central"])
        np.testing.assert_allclose(result["ends"], [280, 390], atol=1e-10)
