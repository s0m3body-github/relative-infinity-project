"""Reproduce the selection by count, name and type of measured quantity."""

import unittest
import numpy as np
from . import bridge_robust as r


class Selection(unittest.TestCase):
    def test_select(self):
        labels = np.array(
            [
                "34/0:lower",
                "34/105:upper",
                "34/96:lower",
                "36-0.01/96:upper",
                "spin/0:upper",
            ]
        )
        self.assertEqual(
            list(r.select(labels, 694, False)), [True, False, True, False, True]
        )
        self.assertEqual(
            list(r.select(labels, 950, False)), [True, False, True, True, True]
        )
        self.assertEqual(
            list(r.select(labels, 1718, True)), [False, False, True, True, True]
        )
