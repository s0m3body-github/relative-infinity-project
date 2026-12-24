"""Cross-check every plotted trace, its coordinates and the population estimator."""
import unittest
from math import pi,sqrt
import numpy as np
from . import trials as t


class Traces(unittest.TestCase):
    def test_vertices_and_markers(self):
        for n,(grey,red) in t.shots().items():
            for trace,first in ((grey,1),(red,22)):
                self.assertEqual(len(trace["p"]),18 if n==2 else 20)
                self.assertEqual(trace["trial"][0],first)
                self.assertLess(trace["marker_error"],.00005)
                self.assertLess(trace["x_error"],.015)
                self.assertTrue(all(0.<y<1. for y in trace["p"]))

    def test_matching_exposures(self):
        for n,scan in t.scans().items():
            self.assertEqual(len(scan),{30:11,60:11,90:8}[n])
            x = [k["delay"] for k in scan]
            self.assertEqual(x,sorted(set(x)))
            self.assertTrue(set(t.DELAYS[n])<=set(x))
            self.assertLess(max(abs(v["native_us"]-v["delay"]) for v in scan),.01)

    def test_gain_complement_and_noise(self):
        x = np.cos((np.arange(2048)+.5)*pi/2048)
        for c in (0.,.35,1.):
            a = t.signal(x,c,"gain",.55)
            b = t.signal(-x,c,"gain",.45)
            np.testing.assert_allclose(a+b,1.,atol=1.e-13)
            p = t.signal(x,c,"fixed",.5)
            self.assertAlmostEqual(np.var(p)*8,c*c)
        self.assertAlmostEqual(t.signal(1.,1.,"gain",.51),1.)
        self.assertAlmostEqual(t.signal(-1.,1.,"gain",.51),0.)
        x = np.array([-.02,.02])
        self.assertAlmostEqual(t.score(np.array([.5]),.03,"fixed",.5,64)(0.),
                               -np.log(.03*sqrt(2*pi)))

    def test_extreme_noise_free_samples(self):
        lo,hi = t.fit(np.full(20,.5),.03,"fixed",.5,128,64),t.fit(np.tile([.01,.99],10),.03,"fixed",.5,128,64)
        self.assertAlmostEqual(lo["contrast"],0.)
        self.assertGreater(hi["contrast"],.95)

    def test_analytic_envelopes(self):
        x = np.linspace(-60,60,21)
        c = .5*np.exp(-.5*((x+1.)/14)**2)
        for method,s in (("printed",.08+c),("variance",np.hypot(.08,c))):
            self.assertAlmostEqual(t.curve(x,s,method,None)["time"],14.,places=5)
