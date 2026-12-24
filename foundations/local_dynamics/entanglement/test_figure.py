"""Geometry and color controls for published local tomography."""
import unittest
import numpy as np
from .figure import read_xy


class Figure(unittest.TestCase):
    def test_s5_directions(self):
        times = np.array([4,95,190,280])
        p, q = read_xy(times,0,0,2,60)
        self.assertGreater(np.nanmax(p,axis=1).min(),.82)
        self.assertEqual(np.nanargmax(p,axis=1).tolist(), [2,1,0,2])
        self.assertGreater(q[0,2],.93)
