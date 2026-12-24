"""Nonnegative third-shell multipliers imply a sharp required calibration."""

import unittest
import numpy as np
from . import g_integer as g


class Exact(unittest.TestCase):
    def test_strip(self):
        y = np.zeros((3, 106, 2))
        y[:, :, 1] = 1.0
        z = np.zeros((3, 20))
        z[:, 17] = [0.06, 0.08, 0.09]
        data = {"atom-H": (y, z)}
        d = [("atom-H/n3/17:upper", 0.5)]
        r = g.witness(data, d)
        self.assertAlmostEqual(r["lower"], 0.06 / 0.042506509363921086)
        self.assertEqual(r["closest"], 0)
        with self.assertRaises(ValueError):
            g.witness(data, [(d[0][0], -1.0)])
        with self.assertRaises(ValueError):
            g.witness(data, [("atom-H/105:upper", 1.0)])
