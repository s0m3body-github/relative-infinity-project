"""Counterexamples and limiting checks set before implementing the experiment."""
import unittest
from . import passive as p


class Benchmarks(unittest.TestCase):
    def test_equal_rapidity(self):
        from math import exp
        a,b = p.split(.01,1.)
        self.assertAlmostEqual(exp(p.ETA),1.02)
        self.assertAlmostEqual(a,.004975246918104,places=14)
        self.assertAlmostEqual(a+b,.01)
        self.assertAlmostEqual((1+2*a)**2,1.02)

    def test_work(self):
        self.assertAlmostEqual(p.cost(.01,.001,1.),.10005)
        for fraction in (0.,.001,.01,.05,.1):
            d = fraction*.01
            self.assertAlmostEqual(1-p.returned(.01,d,0.)/p.returned(.01,0.,0.),p.cost(.01,d,1.))
            self.assertGreater(1-p.returned(.01,d,.001)/p.returned(.01,0.,0.),p.cost(.01,d,1.))

    def test_jitter(self):
        self.assertAlmostEqual(p.bound(1/3),2/3)
        self.assertEqual(p.bound(.75),1.)
        self.assertEqual(p.bound(0.),0.)
        with self.assertRaises(ValueError):
            p.bound(1.1)

    def test_extremes(self):
        self.assertLess(p.benchmark(192,0.,64)["state_ratio"],1.e-8)
        self.assertLess(p.benchmark(384,5.,64)["state_gap"],1.e-8)
