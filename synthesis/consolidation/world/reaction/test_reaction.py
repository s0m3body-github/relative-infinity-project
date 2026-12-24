"""Specify the controls before adding a source reaction to the preview."""
import unittest
from math import sqrt, pi
import numpy as np
from . import law as m


class ReturnedWork(unittest.TestCase):
    def test_exact_pulse_keeps_the_angular_endpoint(self):
        for rotation in ((1, 0), (3, 4), (-3, 4)):
            v = m.pulse(rotation)
            self.assertTrue(v["balanced"])
            self.assertGreater(v["missing_endpoint"], 0)
            self.assertGreater(v["empty_tail"], 0)
            self.assertGreater(v["changing_frame"], 0)

    def test_direct_force_recovers_both_analytic_losses(self):
        for e in (0., .00038, .08, .61):
            x = m.evaluate(e, .5, "direct", 2048)
            self.assertAlmostEqual(x["work_ratio"], 1., places=10)
            self.assertAlmostEqual(x["torque_ratio"], 1., places=10)
            self.assertAlmostEqual(x["de"], m.reference(e)[2], delta=3.e-10)
            self.assertAlmostEqual(x["de_y"], 0, delta=3.e-10)

    def test_power_alone_is_insufficient(self):
        x = m.evaluate(.61, .22, "stored", 4096)
        self.assertGreater(abs(x["work_ratio"]-x["torque_ratio"]), 1.e-3)
        self.assertGreater(abs(x["de"]-x["work_ratio"]*m.reference(.61)[2]), .001)
        self.assertGreater(abs(x["de_y"]), .001)
        self.assertGreater(m.evaluate(.61,.22,"receiver",2048)["closure"],.01)
        self.assertLess(x["closure"], 1.e-10)

    def test_fixed_circular_harmonic_has_no_lag_penalty(self):
        for lag in (.1, 1., 4.):
            for kind in ("flight", "stored", "direct"):
                r = m.evaluate(0, lag, kind, 1024)
                self.assertAlmostEqual(r["work_ratio"],1)
                self.assertAlmostEqual(r["torque_ratio"],1)
                self.assertEqual(r["de"],0)
            self.assertAlmostEqual(m.evaluate(0,lag,"inertial",1024)["work_ratio"],
                                   np.cos(lag)**2)

    def test_spectral_signs_and_missing_axial_channel(self):
        for kind in ("stored","reverse","inertial","flight"):
            r = m.evaluate(.6,.4,kind,2048)
            self.assertLess(r["closure"],1.e-10)
            self.assertGreater(r["negative_fraction"],0)
            self.assertGreater(r["axial_fraction"],0)
            self.assertAlmostEqual(r["de"],r["de_vector"],places=9)
        with self.assertRaises(ValueError):
            m.evaluate(.3,-.1,"stored",1024)
