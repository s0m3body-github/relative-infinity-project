"""A pitch-independent check of the derivatives of the free rotations."""
import unittest

import numpy as np

from ..spectrum import traceless
from .track import Shaped, check, target


class TrackTest(unittest.TestCase):
    def test_basis(self):
        for j in range(16):
            for k in range(j,16):
                a=np.zeros((16,16))
                a[j,k]=a[k,j]=.01
                a=traceless(a)
                for order in (1,2):
                    t=Shaped(a,order)
                    self.assertLess(check(t,a),5.e-10)

    def test_trace_and_timing(self):
        with self.assertRaises(ValueError):
            Shaped(.01*np.eye(16),1)
        with self.assertRaises(ValueError):
            Shaped(target(),-1)
        a=target()
        self.assertGreater(check(Shaped(a,0),a,1),.01)
        self.assertLess(check(Shaped(a,1),a),5.e-10)
        self.assertLess(Shaped(a,1).bounds()["stiffness"],1.)

    def test_potential_is_primitive(self):
        t=Shaped(target(),1)
        h=1.e-6
        for u in (.03,.43,.97):
            b,d=t.profile(u)
            hi=t.profile(u+h)
            lo=t.profile(u-h)
            np.testing.assert_allclose((hi[0]-lo[0])/(2*h),d,atol=2.e-8)
            np.testing.assert_allclose((hi[1]-lo[1])/(2*h),t.slope(u)[1],atol=2.e-6)
            self.assertTrue(np.array_equal(b,b.T))
