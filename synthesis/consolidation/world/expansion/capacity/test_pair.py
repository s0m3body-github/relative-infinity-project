"""Acceptance, signed readouts and controls specified before the calculation."""
import math
import unittest
from . import pair as p


class Pair(unittest.TestCase):
    def test_exact_polynomial_and_cut(self):
        self.assertAlmostEqual(p.norm(1), .75)
        self.assertAlmostEqual(p.norm(4), 315/256)
        self.assertAlmostEqual(p.axis(0, 1)[0], .6)
        self.assertAlmostEqual(p.state("100", 0, k=1)["loss"], .064)
        for k in p.ORDERS:
            self.assertEqual(p.axis(2, k), (0., 0.))
            self.assertEqual(p.state("100", 2, k=k)["yield"], 1.)
            self.assertEqual(p.state("101", 0., u=0., k=k)["g"], 0.)
        with self.assertRaises(ValueError):
            p.state("101", .5, a=2.)

    def test_budget_and_signs(self):
        for mode in p.MODES:
            row = p.state(mode, .5, a=1.2)
            self.assertAlmostEqual(row["volume_budget"], 1 if mode[-1]=="1" else 1.2**3)
            self.assertLessEqual(row["yield"], 1.)
            self.assertGreater(row["yield"], .5)
        for mode in ("000", "111"):
            self.assertEqual(p.state(mode, .5)["g"], 0.)
            self.assertAlmostEqual(p.state(mode, .5, a=.8)["yield"], p.state(mode, .5, a=1.2)["yield"])
        self.assertGreater(p.state("100", .5)["g"], 0.)
        self.assertLess(p.state("101", .5)["g"], 0.)
        self.assertGreater(p.state("101", 1.5)["g"], 0.)
        self.assertGreater(p.state("110", .5)["g"], 0.)
        self.assertEqual(p.state("100", 0.)["g"], 0.)

    def test_shape_derivative(self):
        for mode in p.MODES:
            for k in p.ORDERS:
                for direction in p.DIRECTIONS:
                    for z in (0., .5, 1., 1.5, 2., 3.5):
                        def measure(t):
                            return p.state(mode, z, direction, k, math.exp(t))
                        dt = 1.e-5
                        slope = (math.log(measure(dt)["yield"])-math.log(measure(-dt)["yield"]))/(2*dt)
                        self.assertAlmostEqual(measure(0.)["g"], slope, delta=2.e-9)

    def test_observations(self):
        s = p.observations()
        self.assertAlmostEqual(s["cavity"]["value"], 5.9)
        self.assertAlmostEqual(s["cavity"]["band"][0], -1.7)
        self.assertAlmostEqual(s["cavity"]["band"][1], 13.5)
        self.assertAlmostEqual(s["earlier"]["value"], 6.6)
        self.assertAlmostEqual(s["matched"]["band"][0], -3.970791862723925)
        self.assertEqual(len(p.H), 6)
        for h in p.H.values():
            fixed = p.readouts(h, 0., "000", 0)
            self.assertEqual(fixed, p.readouts(h, .2, "111", 0))
            self.assertTrue(all(x["inside"] for x in fixed.values()))
            stretch = p.readouts(h, 0., "000", 1)
            self.assertLess(stretch["cavity"]["residual"], 0)
            self.assertFalse(stretch["length"]["inside"])
            atomic = p.readouts(h, .1, "011", 0)
            self.assertTrue(atomic["matched"]["inside"])
            self.assertFalse(atomic["cavity"]["inside"])
            optical = p.readouts(h, .1, "010", 0)
            self.assertGreater(optical["matched"]["residual"], 0.)
            self.assertTrue(optical["cavity"]["inside"])
            self.assertFalse(optical["era"]["inside"])
            self.assertAlmostEqual(p.readouts(h, 0., "000", 0)["cavity"]["residual"], -5.9)
