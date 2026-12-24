"""Withhold one numerical repetition, keeping the observation on the other targets."""

import unittest
import numpy as np
from . import g_isolate as g


class Isolate(unittest.TestCase):
    def test_isolate(self):
        names = np.array(
            [
                "atom-H4/61:upper",
                "atom-H/61:upper",
                "atom-H4/n3/17:lower",
                "atom-A4/61:upper",
                "target-L/61:lower",
            ]
        )
        self.assertEqual(list(g.keep(names, "H4-40")), [False, True, True, True, True])
        self.assertEqual(list(g.keep(names, "H4")), [False, True, False, True, True])
        with self.assertRaises(ValueError):
            g.keep(names, "all")
