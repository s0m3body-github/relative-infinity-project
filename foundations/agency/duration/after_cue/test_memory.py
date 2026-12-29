"""Adverse controls for late decoding and deletion."""
import unittest
import numpy as np
from . import memory as m


class BoundsTest(unittest.TestCase):
    def test_blind(self):
        same = np.array([[.2, .5], [.2, .5]])
        self.assertAlmostEqual(m.minimum(same, .1), 0.)
        self.assertAlmostEqual(m.linear(same, .1), 0.)

    def test_select_tails(self):
        # Start with .25 at 0, .50 at 1/2, .25 at 1. Remove either tail.
        means = np.array([[1/3, 2/3], [2/3, 1/3]])
        for q, expected in ((0., 1/3), (.25, 0.), (.2, 1/15)):
            self.assertAlmostEqual(m.minimum(means, q), expected)
            self.assertAlmostEqual(m.linear(means, q), expected)
            self.assertAlmostEqual(m.construct(means, q)["distance"], expected)

    def test_extreme(self):
        endpoints = np.array([[0., 1.], [1., 0.]])
        for q in (0., .1, .49, .5):
            self.assertAlmostEqual(m.linear(endpoints, q), 1-2*q)
        self.assertAlmostEqual(m.bit(endpoints)["distance"], 1.)
        with self.assertRaises(ValueError):
            m.minimum(2*endpoints, 0.)

    def test_one_bit_geometry(self):
        # Increasing the first coordinate and decreasing the second meet different edges.
        y = np.array([[.1, .6], [.5, .2]])
        self.assertAlmostEqual(m.minimum(y, 0.), .4)
        self.assertGreater(m.bit(y)["distance"], .4)
        self.assertLess(m.bit(y)["residual"], 1e-12)

    def test_pooling(self):
        self.assertAlmostEqual(m.budget([.5, .2], .1), .4)
        self.assertAlmostEqual(m.budget([.5, .2], .5), .1)
        self.assertAlmostEqual(m.budget([.5, .2], .7), 0.)

    def test_orders(self):
        y = m.by_order([[1, 1.1], [2, 2.2]])
        np.testing.assert_allclose(y, [[1, 2.2], [2, 1.1]])

    def test_unbounded(self):
        y = np.array([[1., 2.], [2., 1.]])
        self.assertAlmostEqual(m.no_ceiling(y)["distance"], 1/3)
        self.assertAlmostEqual(m.no_ceiling(100*y)["distance"], 1/3)
        self.assertAlmostEqual(m.no_ceiling(y[:, ::-1])["distance"], 1/3)
        with self.assertRaises(ValueError):
            m.no_ceiling(np.array([[0., 0.], [1., 1.]]))

    def test_closed_endpoints(self):
        y = np.array([[.4, .9], [.7, .3]])
        for q in (0., .0319, .1, .2, .375):
            w = m.construct(y, q)
            for name in ("decoder", "states", "dropped_one", "dropped_zero"):
                self.assertGreaterEqual(np.min(w[name]), 0.)
                self.assertLessEqual(np.max(w[name]), 1.)
            np.testing.assert_allclose((np.array(w["states"]) @ w["decoder"]
                                       - w["dropped_one"])/(1-q), y, atol=1e-12)
        self.assertGreaterEqual(np.min(m.no_ceiling(y)["decoder_seconds"]), 0.)
