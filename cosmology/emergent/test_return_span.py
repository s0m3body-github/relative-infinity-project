"""Directed echoes after a passage and the danger of appending to a lost clock."""
import unittest
import numpy as np
from . import return_span as q


class Interval(unittest.TestCase):
    def test_sides(self):
        t = np.arange(600.)/2
        x = np.zeros_like(t)
        y = 10-t*.1
        sends = np.array([0.,100.,128.])
        v = q.direct(t,x,y,t,sends)
        np.testing.assert_allclose(v,[10/1.1,0.,2.8/.9],atol=1.e-10)
        np.testing.assert_allclose(v,q.direct(t,-x,-y,t,sends),atol=1.e-10)

    def test_crossing(self):
        self.assertEqual(q.exchanges([3.,0.,-.7,-1.2,-2.,0.,1.5]),[3,6])
        self.assertEqual(q.exchanges([3.,.1,-.3,.5,-.4]),[])

    def test_lost(self):
        t = np.arange(30.)
        a = np.exp(-.05j*t)
        b = a.copy()
        b[10] = b[9]
        self.assertEqual(q.gate(t,0*t,t*0+12,a,b)[0],10)
        self.assertEqual(q.gate(t,0*t,12+t*1.1,a,a)[0],1)

    def test_equal_after_wrap(self):
        t = np.arange(60.)
        a = np.exp(-.4j*t)
        self.assertEqual(q.gate(t,0*t,t*0+12,a,a)[0],60)
        a[49] = a[48]
        self.assertEqual(q.gate(t,0*t,t*0+12,a,a)[0],49)
