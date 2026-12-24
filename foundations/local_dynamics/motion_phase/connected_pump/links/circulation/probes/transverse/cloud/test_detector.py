"""Falsifiers for block splitting, nominal versus literal timing and image scoring."""
import unittest
import numpy as np


class Detector(unittest.TestCase):
    def test_intervals(self):
        from . import study as s
        vals=np.arange(72,dtype=float)
        vals[4]=vals[3]
        cuts=s.divide(vals,4)
        self.assertEqual(cuts[0],(0,5))
        self.assertEqual([j for lo,hi in cuts for j in range(lo,hi)],list(range(48)))
        self.assertAlmostEqual(s.config("trace","main")["duration"],50.)
        self.assertTrue(7.<s.config("literal","main")["duration"]<8.)
        self.assertEqual(s.config("forward","main")["duration"],50.)
        self.assertEqual(s.config("15","main")["duration"],15.)
        for k in ("trace","literal","weak","strong"):
            self.assertEqual(len(s.samples(k)),len(s.observations(k)))
        self.assertAlmostEqual(s.samples("trace")[-1],2.)
        self.assertGreater(s.samples("strong")[-1],10.)
        self.assertLess(s.samples("strong")[-1],11.)

    def test_thermal_and_slope(self):
        from . import study as s
        from .. import model
        E=np.arange(72,dtype=float)
        p,tail=s.occupation(E,20,1.2,48,500)
        self.assertAlmostEqual(p.sum(),20.,places=7)
        self.assertLess(tail,1.e-7)
        self.assertAlmostEqual(s.read("forward",np.arange(1,7)),1.)
        self.assertAlmostEqual(s.read("5",np.array([.2,1.4])),.7)
        self.assertEqual(s.measure("sliding",.94)["z"],0.)
        self.assertLess(s.measure("15",.3)["z"],0.)
        self.assertTrue(model.pump.RATE>0)
