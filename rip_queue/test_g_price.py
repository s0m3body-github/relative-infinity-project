"""Both missing events and omitted inequalities must re-enter the scale search."""

import unittest
import numpy as np
from . import g_price as g


class Price(unittest.TestCase):
    def test_refine(self):
        l = np.array(["upper-A", "upper-B"])
        a = -np.array([[2.0, 0.5], [1.0, 2.0]])
        t = g.price(l, a, np.ones(2), [0])
        self.assertAlmostEqual(t["estimate"], 1.4)
        self.assertEqual(len(t["dual"]), 2)
        self.assertEqual(len(t["trial"]), 2)
        self.assertGreater(t["iterations"], 1)
