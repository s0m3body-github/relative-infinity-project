"""Generate omitted detector conditions until a mixture passes or is excluded."""

import unittest
import numpy as np
from . import geometry_price as g


class Pricing(unittest.TestCase):
    def test_closed(self):
        rows = [
            (0.0, 34, k, dict(lower=0.0, upper=1.0, observed=0.5)) for k in range(2)
        ]
        ids = np.array([9, 17])
        x = np.ones((2, 2, 2))
        x[..., 0] = [[0.5, 2.0], [2.0, 0.5]]
        t = g.price(x, rows, ids, [0])
        self.assertAlmostEqual(t["maximum"], -1 / 3)
        self.assertEqual(len(t["rounds"]), 2)
        self.assertEqual(len(t["edges"]), 2)
        x[..., 0] = [[0.5, 1.3], [1.3, 0.5]]
        z = g.price(x, rows, ids, [0])
        self.assertEqual(len(z["weights"]), 2)
        self.assertLess(max(abs(z["full_signed"])), 1.0)

    def test_definitions(self):
        cols = g.columns()
        self.assertEqual(len(cols), 406)
        self.assertTrue(all(k[-1]["priority"] for k in cols))
        self.assertEqual(len(g.seed(cols)), 35)
