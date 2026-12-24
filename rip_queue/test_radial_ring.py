"""Bounds for any nonnegative radial acceptance and exact toy contractions."""

import unittest
import numpy as np
from flint import arb, arb_poly, ctx
from . import radial_ring as rr


class Ring(unittest.TestCase):
    def test_contract(self):
        z = np.array([[[1 + 2j, 3 - 4j], [0, 1.0]]])
        inc = np.ones(z.shape) * 0.25
        tags = [(), ("r", 0, 1), ("i", 0, 1), ("q", 0, 0, 1), ("q", 0, 0, 0)]
        np.testing.assert_array_equal(rr.features(tags, z, inc), [[1, 3, -4, -5, 5.25]])

    def test_polynomial(self):
        with ctx.workprec(192):
            y = arb_poly([1, 1, -1])
            b = rr.bern_matrix([y], 32)
            self.assertTrue(b[0, 0].contains(1) and b[0, 32].contains(1))
            self.assertGreater(b[0, 16], 1.25)

    def test_guard(self):
        with self.assertRaises(ValueError):
            rr.guard(10, 1.0, 2.0, 0.1)
        self.assertLess(rr.guard(1500, 100.0, 1.0e-14, 1.0e-23), 1.0e-7)
