"""Preserve control labels, signed tests, and fixed event probabilities."""

import unittest
import numpy as np
from . import flight_scores as fs


class Scores(unittest.TestCase):
    def test_controls(self):
        names = fs.labels()
        self.assertEqual(len(names), 188)
        self.assertEqual(len([v for v in names if fs.control(v)]), 154)
        self.assertEqual(len(fs.HIGHLIGHTS), 14)
        self.assertEqual(len(fs.HEAD), 12)
        self.assertTrue(all(fs.km.ROWS[i]["priority"] for i in fs.HIGHLIGHTS))
        z = fs.frozen()
        self.assertEqual(
            [
                len(z[k])
                for k in (
                    "resolved-angles-both",
                    "all-both",
                    "resolved-medium",
                    "resolved-control",
                )
            ],
            [22, 29, 23, 27],
        )
        for mix in z.values():
            self.assertAlmostEqual(sum(x for i, x in mix), 1.0)

    def test_pooled(self):
        labels = [(1, 2, 3, dict(lower=0.48, observed=0.5, upper=0.52, priority=True))]
        x = np.array([[[1.0, 10.0]], [[0.8, 1.0]]])
        z = fs.solve(x, labels, np.array([5, 12]))
        self.assertEqual({i for i, w in z["weights"]}, {5, 12})
        self.assertLess(abs(z["signed"][0]), 1.0)
        self.assertLess(fs.solve(x[:1], labels, np.array([5]))["maximum"], 0.0)
