"""Old windows, detector normalization and stretched log backgrounds."""
import unittest
from . import spatial_history as s
import numpy as np


class Spatial(unittest.TestCase):
    def test_interpolation(self):
        src = s.c.initial(24,"base","low",0.,.5)
        src.phi[:] = np.exp(.1*np.cos(2*np.pi*src.x/48))-1
        x = np.arange(577)/12
        h = s.offset(src,x,2)
        np.testing.assert_allclose(np.log1p(h),.1*np.cos(2*np.pi*x/96),atol=1.e-10)

    def test_fixed_labels(self):
        t = np.arange(961)/4
        phase = np.stack((.8*t,.6*t))
        ref = s.edges(phase,t)
        row = s.measure(phase,t,ref)
        self.assertLess(abs(row["ppm"]),1.e-6)
        self.assertLess(abs(row["clock14"]),1.e-6)
        self.assertLess(max(abs(v) for v in row["mapped"]),1.e-6)

    def test_original_peak(self):
        row = s.baseline(96)
        self.assertAlmostEqual(row["ppm"],-193.501461993,places=6)
        self.assertEqual(row["cycle"],38)

    def test_compare_every_interval(self):
        row = s.history_error([1.,-2.,4.],[1.,2.,4.])
        self.assertEqual(row["index"],1)
        self.assertEqual(row["signed"],-4.)
