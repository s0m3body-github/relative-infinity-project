"""Fit a single event distribution to all specified preparations."""

import unittest
import numpy as np
from . import flight_trials as ft


class Trials(unittest.TestCase):
    def test_sizes(self):
        shape = (2, len(ft.fs.W), 2, 106, 2)
        a = np.ones(shape)
        c = np.ones((2, 188))
        p = np.ones((2, 17, 2))
        v, labels = ft.panel(a, c, p, ft.fs.HIGHLIGHTS, 5)
        self.assertEqual(len(labels), 316)
        self.assertEqual(v.shape, (2, 316, 2))
        self.assertEqual(sum(r[0] == "width" for r in labels), 2)
        self.assertEqual(sum(r[0] == 100 for r in labels), 76)
        self.assertEqual(sum(r[0] == 54 for r in labels), 22)
        self.assertTrue(np.all(v[..., 1] > 0))
        v, labels = ft.panel(a, c, p, ft.fs.km.ALL, 1, energies=(100, 50))
        self.assertEqual(len(labels), 282)

    def test_search(self):
        x = np.array([[[1.0, 10.0]], [[0.8, 1.0]], [[0.5, 2.0]]])
        labels = [(1, 2, 3, dict(lower=0.48, observed=0.5, upper=0.52, priority=True))]
        sol = ft.decide(x, labels, np.array([15, 12, 23]))
        self.assertLess(abs(sol["signed"][0]), 1.0)
        self.assertLess(
            ft.decide(x[[0, 2]], labels, np.array([15, 23]))["maximum"], 0.0
        )
