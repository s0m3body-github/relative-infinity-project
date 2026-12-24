"""Distinguish a failed local zero from a lost material distribution."""
import unittest
import numpy as np
from . import passage as p


class Passage(unittest.TestCase):
    def test_branch(self):
        x = np.arange(-48*8,48*8)/8
        w = np.exp(-((x-47.6+48)%96-48)**2)
        a = p.centre(np.stack((w,w)),8,np.exp(2j*np.pi*x/96),-48)
        self.assertAlmostEqual(a[0],-48.4,places=8)
        self.assertGreater(a[1].real,1.98)
        self.assertGreater(a[2],.99)

    def test_transition(self):
        g = np.array([3.,.1,-.1,.2,-.4,-5.,-.2,4.])
        self.assertEqual(p.passes(g),[4,7])

    def test_exact(self):
        t = np.arange(577.)
        x = .00001*t*t
        y = 36-.02*t
        v = p.paths(t,x,y,t**2)
        self.assertLess(v["defect"],1.e-9)
        self.assertGreater(v["order"][0],0.)
        self.assertLess(v["reverse_rigid"][0],0.)
