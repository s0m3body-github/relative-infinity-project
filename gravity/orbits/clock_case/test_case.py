"""Regression conditions written before implementing the comparison."""
import math
import unittest
from fractions import Fraction

import numpy as np

from . import optics, tracking


class Tests(unittest.TestCase):
    def test_schwarzschild_limit(self):
        for u in (0., .05, .6, 1.):
            f,h,a,b = optics.field("one", "harmonic", u)
            np.testing.assert_allclose([f,h,a,b], [(1-u/2)/(1+u/2), (1+u/2)**2,
                                                   1/(1-u*u/4), 1/(1+u/2)])
        self.assertAlmostEqual(optics.critical("one", "harmonic")[1], 3*math.sqrt(3))

    def test_independent_minima(self):
        self.assertAlmostEqual(optics.critical("one", "inverse")[1], (11+5*math.sqrt(5))/4)
        self.assertAlmostEqual(optics.critical("limit", "inverse")[1], 2*math.e)
        for clock in optics.CLOCKS:
            for ruler in optics.RULERS:
                u, impact = optics.critical(clock, ruler)
                for x in (u-1e-4, u+1e-4):
                    f,h,_,_ = optics.field(clock, ruler, x)
                    self.assertGreater(h/(x*f), impact)
                if ruler == "inverse":
                    self.assertGreaterEqual(impact+1e-12, 2*math.e)

    def test_counting_and_reversibility(self):
        self.assertAlmostEqual(optics.field("one", "inverse", .1)[0], 95/105)
        for key in optics.CLOCKS:
            f = lambda u: optics.field(key, "inverse", u)[0]
            self.assertAlmostEqual((f(1e-4)**2 + f(-1e-4)**2-2)/4e-8, optics.beta(key), places=6)
            if key != "checks":
                self.assertAlmostEqual(f(.42)*f(-.42), 1.)
        with self.assertRaises(ValueError):
            optics.field("one","inverse",2.)

    def test_derivatives_and_spatial_control(self):
        for clock in optics.CLOCKS:
            for ruler in optics.RULERS:
                f,h,a,b = optics.field(clock,ruler,.34)
                plus = optics.field(clock,ruler,.340001)
                minus = optics.field(clock,ruler,.339999)
                self.assertAlmostEqual((minus[0]-plus[0])/(2e-6*f),a,places=7)
                self.assertAlmostEqual((plus[1]-minus[1])/(2e-6*h),b,places=7)
        self.assertTrue(optics.summary("one","harmonic")["default"]["VLTI"])
        self.assertFalse(optics.summary("limit","inverse")["default"]["VLTI"])

    def test_drift_bounds(self):
        times = [0,2,11,45]
        v = [Fraction(x) for x in [9,1,6,13]]
        for k in (3,4):
            shifted = [r+sum(17*t**p for p in range(k-1)) for t,r in zip(times,v)]
            result = tracking.contrast(times[:k],v[:k])
            self.assertEqual(result,tracking.contrast(times[:k],shifted[:k]))
            self.assertLessEqual(abs(result),max(map(abs,v)))

    def test_tracking(self):
        out = tracking.analyze()
        self.assertEqual(out["counts"], {"early":593, "later":220})
        self.assertEqual(len(out["stations"]),13)
        self.assertAlmostEqual(out["later"]["linear_clock"]["rms"],8515.97,places=2)
        self.assertAlmostEqual(out["later"]["gr"]["rms"],1.99,places=2)
        self.assertGreater(out["stations"]["35/35"]["linear_clock"]["affine_floor"],13867)
        self.assertTrue(all(v["linear_clock"]["affine_floor"] > 206 for v in out["stations"].values()))
