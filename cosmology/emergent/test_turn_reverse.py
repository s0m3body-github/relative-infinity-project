"""The physical reversal is a forward evolution of transformed fields."""
import unittest
import numpy as np
from . import turn_reverse as r


class Reverse(unittest.TestCase):
    def test_involution(self):
        a = r.p.launch("AB","light",96,8,.03)
        r.step(a,8,7)
        old = r.copy(a)
        r.intervene(a,"B",8)
        x,y = r.account(old,8),r.account(a,8)
        np.testing.assert_allclose(x["Q"],y["Q"],atol=2.e-13)
        self.assertAlmostEqual(x["P"],-y["P"],11)
        self.assertAlmostEqual(x["E"],y["E"],11)
        r.intervene(a,"B",8)
        self.assertEqual(r.error(a,old),0.)

    def test_trajectory(self):
        for mode in ("light","static","off"):
            a = r.p.launch("AB",mode,96,8,.03)
            b = r.copy(a)
            r.step(a,8,41)
            r.intervene(a,"B",8)
            r.step(a,8,41)
            r.intervene(a,"B",8)
            self.assertLess(r.error(a,b),5.e-12)

    def test_partial(self):
        a = r.p.launch("AB","light",192,8,.05)
        r.step(a,8,35)
        for tag in ("C","D","mean","fluct","CD","far8","G"):
            b = r.copy(a)
            r.intervene(b,tag,8)
            np.testing.assert_array_equal(b.z,a.z)
            if tag=="G":
                self.assertAlmostEqual(a.h[1].mean(),b.h[1].mean(),12)
                self.assertLess(r.balance(b,8),2.e-10)
            elif tag!="far8":
                self.assertAlmostEqual(r.account(a,8)["E"],r.account(b,8)["E"],11)

    def test_known_speed(self):
        t = np.arange(0.,6.,.25)
        record = r.cross(t,24.-t,21.5)
        self.assertAlmostEqual(record[0],2.5)
        self.assertAlmostEqual(record[1],-1.)
        self.assertIsNone(r.cross(t,24.-t,16.))

    def test_checkpoint(self):
        a = r.p.launch("AB","light",96,8,.03)
        self.assertEqual(r.error(r.decode(r.encode(a)),a),0.)
