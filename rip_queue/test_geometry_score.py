"""Reproduce the original 35 inequalities from locked counts."""

import unittest
import numpy as np
from . import geometry_score as gs


class Score(unittest.TestCase):
    def test_locked(self):
        old = gs.prior()
        x = gs.extract(np.array(old["counts"]), np.array(old["other"]))
        self.assertEqual(x.shape, (35, 2))
        e = gs.error(x)
        self.assertGreater(abs(e).max(), 1.0)
        self.assertTrue(all(t[-1]["priority"] for t in gs.columns()))
        for i, (h, n, j, r) in enumerate(gs.columns()):
            if h != 54:
                self.assertAlmostEqual(
                    e[i], old["signed"][gs.fs.W.index(h)][gs.fs.BOTH.index(n)][j]
                )
