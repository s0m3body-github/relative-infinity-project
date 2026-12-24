import unittest
import numpy as np
from . import envelope as m
from .. import pulse


class Aperture(unittest.TestCase):
    def test_exact_resonance_and_midpoints(self):
        for area,w in ((m.pi,60),(m.pi,300),(m.pi/2,30)):
            v = np.linspace(0,1.5,65)
            lo,hi = m.enclose(v,area,w,96)
            x = np.linspace(0,1.5,129)
            a,b = pulse.pulse(x*.001,area,w,1536)
            norm = abs(a)**2+abs(b)**2
            self.assertLess(float(np.max(abs(norm-1))),1.e-11)
            ref = abs(b)**2/norm
            self.assertAlmostEqual(ref[0],np.sin(area/2)**2,places=9)
            for raw,y in zip((b[:-1:2],b[1::2],b[2::2]),(ref[:-1:2],ref[1::2],ref[2::2])):
                if np.any(abs(raw)**2>hi):
                    self.assertTrue(np.all(hi[abs(raw)**2>hi]==1.))
                    self.assertLess(float(max(abs(raw)**2-hi)),1.e-11)
                self.assertTrue(np.all(lo<=y))
                self.assertTrue(np.all(y<=hi))

    def test_monotone_mixtures(self):
        a,b = np.array([3.,1.,.05,2.]),np.array([3.,2.,6.,8.])
        for h in (np.array([1.,1.,0.,0.]),np.array([2.,1.,.3,.01]),np.ones(4)):
            self.assertGreaterEqual(a@h/(b@h)+1.e-12,min(m.ratios(a,b)))
        self.assertLess(a[2]/b[2],min(m.ratios(a,b)))

    def test_balanced_peak(self):
        p = np.array([.1,.3,.5,.75,.9])
        lo,hi = m.balance(p-.1,p+.1)
        self.assertTrue(np.all(4*p*(1-p)>=lo-1.e-12))
        self.assertTrue(np.all(4*p*(1-p)<=hi+1.e-12))
        self.assertEqual(hi[2],1.)
