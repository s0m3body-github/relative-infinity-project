"""Tests for physical cell volumes, moving faces, fluxes and deliberate artifacts."""
import math
import unittest
from . import pair as p
from . import transport as t


class Transport(unittest.TestCase):
    def test_isolated_polynomial_quadrature(self):
        for k in p.ORDERS:
            self.assertAlmostEqual(float(t.interval(-3., 1., k)), 1., places=13)
            self.assertAlmostEqual(float(t.interval(.831, 1., k)-t.interval(.831, -2., k)), 1., places=13)
            self.assertEqual(float(t.interval(1., 1.8, k)), 0.)

    def test_conservation_and_cancellation(self):
        for mode,mesh in (("000",0), ("111",1)):
            for a in (.8, 1., 1.25):
                x = t.solve(mode, .5, "axis", 4, a, mesh, 16, 1)
                self.assertLess(x["budget_error"], 3.e-13)
                self.assertLess(x["flux_error"], 3.e-13)
                self.assertLess(x["travel"], 1.e-13)
                self.assertAlmostEqual(x["g"], 0.)
                self.assertAlmostEqual(x["loss"], x["upwind"])
                self.assertLessEqual(x["error"], x["bound"]+1.e-13)

    def test_moving_centres_and_adverse_slope(self):
        for mesh in (0,1):
            for mode in ("100","101"):
                z = t.solve(mode, .5, "axis", 4, 1., mesh, 32, 0)
                def logged(da):
                    return math.log1p(-t.solve(mode, .5, "axis", 4, math.exp(da), mesh, 32, 0)["loss"])
                self.assertAlmostEqual(z["g"], (logged(1.e-5)-logged(-1.e-5))/2.e-5, delta=3.e-9)
                self.assertEqual(z["g"]>0, mode=="100")
                x = t.solve(mode, .5, "axis", 4, 1.25, mesh, 32, 0)
                self.assertGreater(x["travel"], .01)
                self.assertLess(x["flux_error"], 3.e-13)
                self.assertLessEqual(x["error"], x["bound"]+1.e-13)
                self.assertGreater(abs(x["upwind"]-x["loss"]), 1.e-8)
                self.assertLessEqual(x["courant"], .75)

    def test_disjoint_cell_and_slot_artifacts(self):
        # Supports separated by 0.01 can still share coarse cells.
        x = t.solve("000", 2.01, "axis", 1, 1., 0, 8, 1)
        self.assertGreater(x["loss"], 0.)
        self.assertLess(x["error"], x["bound"])
        y = t.solve("000", 2.01, "axis", 1, 1., 0, 128, 1)
        self.assertEqual(y["loss"], 0.)
        a,b = [t.solve("000", .5, "axis", 4, 1., 0, n, 0) for n in (8,16)]
        self.assertAlmostEqual(a["bad_cell"], a["loss"])
        self.assertAlmostEqual(b["bad_cell"], b["loss"]/8)
        self.assertGreater(b["loss"], .95*a["loss"])
