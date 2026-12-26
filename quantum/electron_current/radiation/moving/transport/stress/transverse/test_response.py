"""Adverse controls specified before the first transverse integration."""
import unittest

from . import coulomb, scalar


class TransverseTests(unittest.TestCase):
    def test_longitudinal_contact_is_essential(self):
        for q in (0., .5, 2.65):
            t = scalar.tensor(q, 32)
            self.assertLess(abs(t["xx"]), 1e-8)
            self.assertLess(t["bare_xx"], -.01)
            self.assertLess(t["mismatch"], 1e-8)
            self.assertAlmostEqual(t["A"], scalar.reduced(q, 32)["A"], places=8)

    def test_known_momentum_and_unknown_improvement(self):
        t = scalar.reduced(0., 40)
        self.assertAlmostEqual(t["A"], 1., places=10)
        self.assertLess(t["minimal"], 0.)
        self.assertGreater(t["half"], 0.)
        self.assertNotAlmostEqual(t["first"], t["second"])
        self.assertAlmostEqual(t["first"]+t["second"], t["minimal"]+t["half"])

    def test_poles_are_distinct_from_stress(self):
        self.assertIsNone(scalar.spectrum(0.)["extra"])
        p = scalar.spectrum(.01)
        self.assertLess(p["extra"], 0.)
        self.assertLess(p["other_slope"], 0.)
        self.assertGreater(p["slope"], 0.)
        for rho in (0., .01):
            m = scalar.reduced(0., 32, rho)
            self.assertAlmostEqual(m["A"], 1.)
            self.assertLess(m["minimal"], 0.)
            self.assertGreater(m["half"], 0.)

    def test_pressure_moment(self):
        for law in ("minimal", "half"):
            p = scalar.pressure(law, 0., 192)
            self.assertLess(abs(p["disks"][-1]["integral"]), 1e-5)
            self.assertLess(abs(p["disks"][-1]["moment"]-p["D"]), 1e-5)
            self.assertLess(p["omitted"], -.01)

    def test_field_stress_and_source_freedom(self):
        for m, target in ((.5, 3.), (.2, 5.25)):
            r = coulomb.solve(m, 256, 24)
            self.assertAlmostEqual(r["trace"], 0., delta=.002)
            self.assertGreater(r["matter"], .99)
            self.assertAlmostEqual(r["points"][0]["D"], target, delta=.002)
            self.assertLess(r["points"][0]["extended"], 0.)
            for p in r["points"]:
                self.assertAlmostEqual(p["analytic"], p["D"], delta=.002)

    def test_published_expression_and_trace_are_separate(self):
        trial = coulomb.solve(.5, 256, 24)
        p = trial["points"][1]
        self.assertAlmostEqual(p["printed"], -89.36474663, places=6)
        self.assertAlmostEqual(p["analytic"], 2.62041, delta=.002)
        for m in (.1, .3, .5):
            for z in (.5, 1.5, 3.5):
                pred = coulomb.compare(z, m)
                self.assertAlmostEqual(pred["trace"], pred["candidate"], delta=1e-7)
                self.assertAlmostEqual(pred["direct"], pred["trace"], delta=1e-7)

    def test_mass_exchange(self):
        a, b = [coulomb.solve(m, 128, 24) for m in (.2, .8)]
        for x, y in zip(a["points"], b["points"], strict=True):
            self.assertAlmostEqual(x["D"], y["D"], places=8)
        self.assertNotAlmostEqual(a["points"][-1]["extended"], b["points"][-1]["extended"])
