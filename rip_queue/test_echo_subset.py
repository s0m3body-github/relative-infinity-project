"""Smaller diagnostic panels must bound the same quantities as the original test."""

import unittest

import numpy as np

from . import echo_subset as sub


class Subset(unittest.TestCase):
    def test_subpanels(self):
        eb = sub.eb
        if not eb.es.sw.LOCAL.is_dir():
            self.skipTest("Needs packet data")
        p = eb.search.Detector(eb.es.sw.LOCAL, None, 34, 54.4).profile(eb.es.SHAPES[49])
        full = eb.Test(p)
        box = np.array([[0.25, 0.4, 0.34, 0.57]])
        for i, k in enumerate(sub.SIZES):
            ids = [eb.ROWS.index(v) for v in sub.ORDER[:k]]
            short = sub.panel(p, k)
            np.testing.assert_array_equal(short.high, full.high[ids])
            np.testing.assert_array_equal(short.low, full.low[ids])
            for mode in (-1, 1, 0):
                for a, b in zip(
                    short.enclose(box, 2, mode), full.enclose(box, 2, mode), strict=True
                ):
                    np.testing.assert_array_equal(a, b[:, ids])
