"""Signed controls frozen before implementing the follow-up."""
import math
import unittest

from .model import Model, CLOCKS, RULERS, transfer
from .stations import observe, enclosure, perturbed
from .rays import propagate, bend, fit
from .material import support, mass


class Exterior(unittest.TestCase):
    def test_domain_and_load(self):
        for x in (0.01, 0.6, 1.4):
            self.assertAlmostEqual(transfer(x), math.exp(-2*math.atanh(x/2)))
            self.assertAlmostEqual(transfer(x)*transfer(.2), transfer((x+.2)/(1+.05*x)))
            self.assertNotAlmostEqual(transfer(x)*transfer(.2), transfer(x+.2))
        for bad in (2., -0.5, math.nan):
            with self.assertRaises(ValueError):
                Model("one", "harmonic").field(bad)
        with self.assertRaises(ValueError):
            observe(Model("one", "inverse"), 1.95, .0625, 32)
        with self.assertRaises(ValueError):
            Model("limit", "radial")

    def test_original_and_stressed_splits(self):
        lo, hi = enclosure()
        self.assertAlmostEqual(lo, .00015694685, places=10)
        for key in CLOCKS:
            if key == "checks":
                continue
            r = observe(Model(key, "inverse"), .2, .0625, 32)
            self.assertTrue(lo-1e-12 <= r["contrast"] <= hi+1e-12)
            self.assertLess(r["spacing_error"], 1e-12)
        self.assertGreater(hi, lo)

    def test_spacing_control(self):
        m = Model("one", "harmonic")
        r = observe(m, .2, .0625, 32)
        self.assertAlmostEqual(r["contrast"], 0, places=12)
        self.assertGreater(r["equal_r"], 1e-5)
        v = [observe(Model(k, "harmonic"), .2, .0625, 32)["contrast"]
             for k in ("two", "near", "closer", "one")]
        self.assertTrue(all(x > y for x, y in zip(v, v[1:])))

    def test_precision(self):
        for err, distinct in ((1e-6, True), (1e-4, False)):
            upper = perturbed(Model("one", "harmonic"), err)[1]
            lower = perturbed(Model("limit", "inverse"), err)[0]
            self.assertEqual(lower > upper, distinct)
            self.assertEqual(lower > 0, distinct)

    def test_radial_endpoint(self):
        r = propagate(Model("one", "inverse"))
        self.assertAlmostEqual(r["throat_u"], 2*math.sqrt(2)-2)
        self.assertAlmostEqual(r["critical_u"], 2*math.sqrt(5)-4)
        self.assertAlmostEqual(r["impact"], (11+5*math.sqrt(5))/4)
        self.assertGreater(r["outside"], r["inside"])
        self.assertGreater(r["travel"][-1]["time"], 1000)
        self.assertLess(r["travel"][-1]["affine"], .5)
        self.assertEqual(r["edge_lapse"], 0)
        self.assertGreater(propagate(Model("closer", "inverse"))["edge_lapse"], 0)
        self.assertAlmostEqual(propagate(Model("limit", "inverse"))["impact"], 2*math.e)
        self.assertAlmostEqual(propagate(Model("one", "harmonic"))["impact"], 3*math.sqrt(3))

    def test_optical_degeneracy_and_endpoints(self):
        for x in (.01, .001):
            a = bend(Model("one", "inverse"), x, 64)
            b = bend(Model("checks", "harmonic"), x, 64)
            self.assertAlmostEqual(a, b, places=14)
            # The first run put the station beyond closest approach. Keep the
            # impossible receiver as a control and place the valid one at 2b.
            with self.assertRaisesRegex(ValueError, "receiver beyond ray domain"):
                bend(Model("one", "inverse"), x, 64, .1)
            self.assertLess(bend(Model("one", "inverse"), x, 64, x/2), a)
        with self.assertRaises(ValueError):
            bend(Model("one", "harmonic"), .25, 64)

    def test_bending(self):
        for key, ruler, quadratic, cubic in (("one", "harmonic", 15*math.pi/4, 128/3),
                                             ("limit", "inverse", 4*math.pi, 48)):
            result = fit(Model(key, ruler), 64, 7)
            self.assertLess(abs(result[0]-quadratic), 1e-7)
            self.assertLess(abs(result[1]-cubic), 1e-3)

    def test_mass_and_support(self):
        for ruler in RULERS:
            self.assertAlmostEqual(mass(Model("one", ruler), .6), 1)
        self.assertGreater(abs(mass(Model("two", "harmonic"), .6)-1), .001)
        a = support(Model("one", "harmonic"))
        self.assertAlmostEqual(a["single"], 0.)
        self.assertLess(a["double"], -1e-7)
        b = support(Model("limit", "inverse"))
        self.assertAlmostEqual(b["single"], 0.)
        self.assertAlmostEqual(b["double"], 0.)
