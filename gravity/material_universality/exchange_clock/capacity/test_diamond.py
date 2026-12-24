import unittest

import numpy as np
from . import diamond as d


class Diamond(unittest.TestCase):
    def test_orders(self):
        for v, extra in (([.2, .8], 1), ([.8, .2], 0)):
            y = d.propagate([.25, .75], v, 1., 1., 2, np.random.default_rng(42))
            lam = d.MODES**2 / 8
            np.testing.assert_allclose(y, np.tile(1 - 2*lam + extra*lam**2, (4, 1)))
        with self.assertRaises(ValueError):
            d.reduce([])

    def test_boost_and_units(self):
        # The same events and random marks in three descriptions of one diamond.
        u, v = np.random.default_rng(97).random((2, 110))
        def reading(a, b):
            return d.propagate(u*a, v*b, a, b, 110, np.random.default_rng(81))
        ref = reading(1., 1.)
        for rapidity in (-3., 1.5, 5.):
            np.testing.assert_array_equal(reading(np.exp(rapidity), np.exp(-rapidity)), ref)
        np.testing.assert_array_equal(reading(2., 2.), ref)

    def test_contact_budget(self):
        p = np.random.default_rng(91)
        u, v = p.random((2, 137))
        for ids, w in d.contacts(u, v, p):
            self.assertLessEqual(len(ids), 16)
            self.assertEqual(len(set(ids)), len(ids))
            self.assertAlmostEqual(sum(w), 137)
        # One retained sample per occupied cell, weighted by population.
        ids, w = d.contacts(u, v, p)[-1]
        bins = d.quadrants(u, v)
        np.testing.assert_array_equal(np.bincount(bins[ids], weights=w, minlength=16),
                                      np.bincount(bins, minlength=16))
