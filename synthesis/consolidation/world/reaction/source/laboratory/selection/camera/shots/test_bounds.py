"""Bound the measured range with independent phase draws and arbitrary additive noise."""
import unittest
from math import pi
import numpy as np
from . import bounds as b


class SampleRange(unittest.TestCase):
    def test_exact_mass(self):
        self.assertAlmostEqual(b.mass(1.,0.,.5,1.),.5)
        self.assertAlmostEqual(b.chance(20,1.,0.,.5,1.),20*.5**19)
        self.assertEqual(b.chance(20,.2,0.,.4,1.),1.)
        self.assertEqual(b.chance(20,0.,0.,.3,1.),1.)

    def test_ratio_modulation(self):
        phase = np.exp(2j*pi*np.arange(32768)/32768)
        for g in [.012,.04+.01j,-.07j]:
            z = .35-.04j
            y = (.5+(z*phase).real)/(1+(g*phase).real)
            for gain in (.8,1.,1.25):
                p = np.sort(gain*y/(1+(gain-1)*y))
                k = max(gain,1/gain)
                for width in (.1,.25,.5):
                    actual = max(np.searchsorted(p,p+width)-np.arange(len(p)))/len(p)
                    self.assertLessEqual(actual,b.mass(np.ptp(y),abs(g),width,k)+.0001)

    def test_enclosure(self):
        for delta in np.linspace(-3.5,0,17):
            v = np.array([-.3,-.05,.05,.3])
            w = np.array([.04,.46,.46,.04])
            z = .47*w
            g = np.array([.01j,-.003,.003j,-.01])
            lower,amp = b.enclose(.5,z,g,v,90,1.)
            y = np.exp(1j*b.phase(90,1.-delta)*v)
            self.assertLessEqual(lower,b.l.contrast(.5,1.,y@z,y@g))
            self.assertLessEqual(abs(y@g),amp+1.e-12)

    def test_visible_phase(self):
        for c in (.01,.3,.97):
            response = b.signal(.5,.5*c,0.,128)
            self.assertAlmostEqual(response["sigma8"],c)
            self.assertAlmostEqual(response["range"],c)
