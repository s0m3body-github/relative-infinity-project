"""Both energy carriers remain mobile. Extra orbitals are constraints on the same weights."""

import unittest
import numpy as np
from . import coherence_interior as q


class Interior(unittest.TestCase):
    def test_mobile(self):
        self.assertTrue(np.all(q.RADII[:-1] > 0))
        self.assertTrue(np.all(q.RADII[:-1] < 1))
        self.assertEqual(q.RADII[-1], 1.0)
        k = np.array([0.01, 0.5, 0.5, 0.12])
        e = np.array([0.12, 0.01, 0.5, -0.5])
        d = q.phase(k, e, np.array([0.0, 0.03, 0.15]), q.RADII)
        self.assertEqual(d.shape, (3, len(q.RADII), 2, 4))
        self.assertTrue(np.all(d[:, :-1] > 0))
        self.assertEqual(d[1, -1, 1, 0], 0.0)
        np.testing.assert_array_equal(d[0, 0, 0], d[0, -1, 1])

    def test_constraints(self):
        for stage, n in (("nominal", 398), ("ten", 526), ("all", 654), ("both", 910)):
            cols, j = q.select(stage, False)
            self.assertEqual(len(cols), n)
            cols, j = q.select(stage, True)
            self.assertEqual(len(set(j)), n + 64)
            self.assertEqual(j[-1], 973)
            self.assertEqual(len(set(t[:3] for t in cols)), n + 64)

    def test_direct_projection(self):
        a, b = q.block(2, np.array([[1j, 3], [2, 4]]))
        np.testing.assert_array_equal(a, [[0, 0], [1j, 1j], [3, 3]])
        np.testing.assert_array_equal(b, [[0, 0], [2, 2], [4, 4]])
