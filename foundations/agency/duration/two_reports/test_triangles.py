"""Orientations, gain changes, correlated errors, and multiplicative clocks."""
from itertools import permutations
import unittest

import numpy as np
from . import triangles as t


class GeometryTest(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0, 0], [1, 0], [0, 2]], float)
        self.idx = np.array(list(permutations(range(3)))).T

    def test_orientation(self):
        dx = t.area(self.x, self.idx)
        self.assertEqual(list(abs(dx)), [2]*6)
        np.testing.assert_array_equal(np.sign(dx)*t.area(self.x[:, ::-1], self.idx), -2)
        np.testing.assert_array_equal(np.sign(dx)*t.area(self.x+19, self.idx), 2)

    def test_identity(self):
        x = np.vstack([self.x, [4, 2], [6, 8]])
        y = x**2 + x[:, ::-1]
        idx = t.triples(len(x))
        lhs = t.area(x, idx) @ t.area(y, idx)
        self.assertAlmostEqual(lhs, len(x)*t.determinant(t.pairs(x, y)))
        self.assertAlmostEqual(lhs, len(x)*t.determinant((x-x.mean(0)).T @ y))

    def test_collinear(self):
        x = np.array([[0.1, 1], [0.2, 2], [0.3, 3]])
        np.testing.assert_array_equal(t.direction(x, self.idx), 0)

    def test_two_gains(self):
        # Each cell holds one scalar. A single fit across cells sees two directions.
        y1 = self.x[:, [0]] * np.array([3, 1])
        y2 = self.x[:, [1]] * np.array([1, 2])
        for y in (y1, y2):
            np.testing.assert_array_equal(t.area(y, self.idx), 0.)
        m = t.pairs(self.x, y1) + t.pairs(self.x, y2)
        self.assertGreater(t.determinant(m), 0)

    def test_covariance(self):
        y = self.x.sum(axis=1)[:, None] * np.array([1, 4])
        e = np.array([[1, 10], [0, 0], [0, 0]])
        np.testing.assert_array_equal(t.area(y+e, self.idx) + t.area(y-e, self.idx), 0.)
        # Shared cross-trial noise can give a false positive.
        np.testing.assert_array_equal(t.area(y+self.x, self.idx) + t.area(y-self.x, self.idx),
                                      2*t.area(self.x, self.idx))

    def test_curve(self):
        z = np.arange(3)
        xy = np.column_stack((z, z**2))
        np.testing.assert_array_equal(t.direction(xy, self.idx)*t.area(xy, self.idx), 2)

    def test_conversion(self):
        w = np.array([[0, 1], [1, 1], [0, 1]])
        y = t.timeline(w, np.array([2000, 2000, 3000]))
        self.assertGreater(t.area(y["fixed2"][0], self.idx)[0], 0)
        np.testing.assert_array_equal(t.area(y["fixed12"][0], self.idx), 0)
