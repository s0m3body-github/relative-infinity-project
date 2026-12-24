"""Cancel the common light normalization and check intervals on raw detector ratios."""

import unittest

import numpy as np

from . import echo_contrast as ec


class Contrast(unittest.TestCase):
    def test_scale_free(self):
        eb = ec.eb
        if not eb.es.sw.LOCAL.is_dir():
            self.skipTest("Needs packet data")
        p = eb.search.Detector(eb.es.sw.LOCAL, None, 34, 54.4).profile(eb.es.SHAPES[49])
        a = np.array([[0.25, 0.4, 0.34, 0.57], [0.0, 0.03, 0.0, 0.08]])
        for i in range(len(ec.PANELS)):
            t = ec.Contrast(p, i)
            self.assertAlmostEqual(
                t.low[-1], (0.413 - 1e-10) / (0.00259 + 1e-10), places=11
            )
            self.assertAlmostEqual(
                t.high[-1], (0.429 + 1e-10) / (0.00199 - 1e-10), places=11
            )
            for mode in (-1, 1, 0):
                lo, hi = t.enclose(a, 2, mode)
                for x in (a[:, ::2], a[:, 1::2]):
                    c = p.counts(t.factors(x, 2, mode), erase=mode == 0)
                    z = np.column_stack(
                        [c[:, t.rows, 0] / c[:, t.rows, 1], c[:, 96, 0] / c[:, 99, 0]]
                    )
                    self.assertTrue(np.all(lo <= z))
                    self.assertTrue(np.all(hi >= z))
