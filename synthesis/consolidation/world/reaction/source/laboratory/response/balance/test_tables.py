"""Interlacing, graph conventions, and a known local timing error."""
import unittest
import numpy as np
from . import tables as t


class Tables(unittest.TestCase):
    def test_irregular_clock(self):
        time = np.array([0.,1.,3.,5.,9.,10.,14.,21.,22.])
        near = np.arange(len(time))%2==0
        y = 31.+time*.007+2.25*near
        a = t.matrix(time,near)
        np.testing.assert_allclose(a@y,2.25,atol=1.e-12)
        y[4] += .004
        self.assertGreater(np.mean(a@y),2.25)
        np.testing.assert_allclose(t.matrix(time,near,4)@y,2.25,atol=1.e-12)

    def test_enclosure(self):
        for k in t.GROUP:
            time,period,near,_ = t.data(k)
            lo,hi = t.enclose(time,period,near,10.)
            for sign in (-1.,1.):
                alt = time+sign*np.cos(time)*.0001
                y = t.omega(period+sign*5.e-6*np.sin(time))
                val = np.mean(t.matrix(alt,near)@y)
                self.assertLessEqual(lo,val)
                self.assertGreaterEqual(hi,val)

    def test_drawing(self):
        for name in t.GROUP:
            p = t.drawing(name)
            self.assertLess(p["time_error"],.06)
            self.assertLess(p["period_error"],.0003)
            self.assertEqual(p["conflicts"],8 if name=="Iempty" else 0)
