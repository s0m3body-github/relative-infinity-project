import unittest
from itertools import product
import numpy as np
from . import gain as g


class Gain(unittest.TestCase):
    def test_corner_and_interior(self):
        # The lower tail is largest only around the centre, not at a corner.
        rows = np.array([[-3, 5, 0], [2, -5, 0], [-3, 0, 5], [2, 0, -5]]+[[3, 0, 0]]*8)
        out = g.cover(rows, 5)
        self.assertEqual(out["upper"], 5)
        self.assertEqual(out["lower"], 5)

    def test_containment(self):
        rng = np.random.default_rng(42)
        for _ in range(12):
            rows = rng.integers(-7, 8, size=(100, 3))
            best = max(g.tails(rows @ [12, a, b])[0] for a, b in product(range(13), repeat=2))
            out = g.cover(rows, 4)
            self.assertLessEqual(best, out["upper"])
            self.assertGreaterEqual(out["upper"], out["lower"])
        self.assertEqual(g.cover(np.zeros((12, 3), dtype=int), 4)["p_bound"], 1.)

    def test_cost_of_order(self):
        # Compare with all allocations of the two marks in one small block.
        x = np.array([1, 4])
        vec = np.array([[1, 3, 7], [3, 2, 4]])
        result = g.coefficients({0: [(x[i], *vec[i]) for i in range(2)]}, 2, 1000)
        self.assertEqual(set(map(tuple, result)), {(0, 0, 0), (6, -3, -9)})
