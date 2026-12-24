"""Continuous search for a storage law at any return phase and contact strength."""

import unittest

import numpy as np

from . import echo_bounds as eb
from . import echo_search as search
from . import echo_store as es


class Bounds(unittest.TestCase):
    def test_quadrants_and_corners(self):
        g = np.logspace(-6, 3, 11)
        for t in [-20.0, -0.7, -0.02, 0.02, 0.7, 20.0]:
            z = (1 + 1j * t) / (1 - 1j * t)
            for k in (0.001, 0.1, 1, 100):
                f = es.factor(z, 1 / (1 + k * g))
                angle = eb.angle(g, 2 * abs(t) / k, abs(t))
                np.testing.assert_allclose(
                    f, np.exp(-1j * np.sign(t) * angle), atol=2e-12, rtol=0.0
                )
        np.testing.assert_allclose(eb.angle(g, 0.0, 0.0), np.pi)
        self.assertEqual(eb.angle(np.array([0.0]), 0.0, 0.0)[0], 0.0)

    def test_enclosure(self):
        if not es.sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        d = search.Detector(es.sw.LOCAL, None, 34, 54.4)
        for i in [3, 20, 123, 246]:
            p = d.profile(es.SHAPES[i])
            test = eb.Test(p)
            a = np.array(
                [
                    [0.4, 0.51, 0.73, 0.81],
                    [0.0, 0.005, 0.0, 0.08],
                    [0.98, 1.0, 0.28, 0.8],
                ]
            )
            for mode in (-1, 1, 0):
                for spin in range(3):
                    small, large = test.enclose(a, spin, mode)
                    for t in (0.0, 0.65, 1.0):
                        vals = a[:, ::2] * (1 - t) + a[:, 1::2] * t
                        f = test.factors(vals, spin, mode)
                        q = p.counts(f, erase=mode == 0)
                        y = q[:, eb.ROWS, 0] / q[:, eb.ROWS, 1]
                        self.assertTrue(np.all(small <= y))
                        self.assertTrue(np.all(large >= y))
