"""Numerical resolution, holes in the stencil and adverse orientation controls."""
from fractions import Fraction as F
import unittest

import numpy as np
from .. import brown as r
from . import sensor as d


class Detector(unittest.TestCase):
    def test_error_disk_and_unresolved_tide(self):
        h = F(1,10)
        th = np.linspace(-np.pi,np.pi,131,endpoint=False)
        for bits in (0,12,20):
            z, valid = d.direction(th, float(h), bits)
            err = d.error2(r.I(h), bits)
            self.assertTrue(valid.all())
            self.assertLess(float(np.max(np.sin(np.angle(z))**2)), float(err.high))
            self.assertTrue(np.all(z.real>0))
        _, valid = d.direction(th, 1.e-4, 8)
        self.assertFalse(valid.any())
        self.assertIsNone(d.floor(r.I(F(1,100)), 8))

    def test_bounds_cover_both_streams(self):
        for bits in (8,20,0):
            x = d.sample(2,bits,1024)
            self.assertEqual(x["valid"], 1024)
            for name in ("near","far"):
                self.assertLessEqual(x["power_floor"], x[name]["min"])
                self.assertLess(x[name]["average"], 1.)
            self.assertGreater(x["reversed_error"], .01)
        self.assertEqual(d.sample(16,8,1024)["status"], "unresolved")

    def test_velocity_and_adverse_clock_gates(self):
        z = d.evaluation([.277, .52, r.EC.R1, r.EC.R2, 84.4])
        self.assertTrue(z["optical"])
        self.assertTrue(z["all_spin_pass"])
        self.assertTrue(z["eight"])
        self.assertFalse(z["eleven_possible"])
        self.assertFalse(d.evaluation([.247,.49,r.EC.R1,r.EC.R2,84.4])["zero_pass"])
