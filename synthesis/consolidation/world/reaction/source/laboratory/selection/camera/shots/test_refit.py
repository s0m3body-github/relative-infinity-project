"""Preserve the previous feasible fits and the failure at excess sample scatter."""
import unittest
import numpy as np
from scipy.stats import f
from . import refit as r


class Repair(unittest.TestCase):
    def test_bad_initial_amplitude(self):
        x = np.arange(-50,51,10)
        y = .09+.99*np.exp(-.5*((x+1.)/12.)**2)
        with self.assertRaises(ValueError):
            r.t.curve(x,y,"printed",None)
        fit = r.fit(x,y)
        np.testing.assert_allclose(fit,[.09,.99,-1.,12.],atol=1.e-7)

    def test_previous_fits(self):
        for n in r.s.INFO:
            if n=="2":
                continue
            x,values,_ = r.s.observations(n)
            ans = r.fit(x,values["box"])
            self.assertAlmostEqual(ans[-1],r.s.INFO[n]["curves"]["box"]["printed"]["time"],places=5)

    def test_extreme_ratio(self):
        for scale in (1.,1.5,4.,7.):
            self.assertAlmostEqual(r.tail(2,scale),2*f.sf(scale,19,19),places=11)
        self.assertAlmostEqual(r.tail(4,1.),1.,places=11)
        self.assertGreater(r.tail(4,3.),r.tail(2,3.))

    def test_far_delays(self):
        self.assertEqual(r.far("60")["delays"],[-100,-70,70,100])
        self.assertEqual(r.far("90")["delays"],[-50,75])
