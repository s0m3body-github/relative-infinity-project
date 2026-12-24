"""Exact basis conversion and checks against the independently sampled symbol."""
import unittest
from fractions import Fraction as F
import numpy as np
from . import witness as w,extended as e


class Witness(unittest.TestCase):
    def test_subdivision(self):
        # x(1-x) in x=p/4 has maximum 1/4 at the first split.
        poly = {(1,0,0):F(1,4),(2,0,0):F(-1,16)}
        q = w.bernstein(poly,2)
        self.assertEqual(q.max(),F(1,2))
        left,right = w.split(q,0)
        self.assertEqual(left.max(),F(1,4))
        self.assertEqual(right.max(),F(1,4))
        self.assertEqual(left.min(),0)

    def test_bonds(self):
        for mode in ("full","mean"):
            case = "3-"+mode+"-2-0"
            b,y,h,d = w.inputs(case)
            g,lam = w.symbol(b,y,h,d)
            c = w.bonds(lam)
            design = e.Design(3,mode=="full")
            vals = w.vector(mode,b,y,h,d)
            np.testing.assert_allclose([float(c[r]) for r in design.keys],design.bonds(vals),
                                       rtol=0.,atol=2.e-13)
            self.assertEqual(w.moments(c)["sum"],1)
            self.assertEqual(w.moments(c)["length"],40*b)
            self.assertEqual(w.moments(c)["fourth"],0)
            if mode=="full":
                for k in ("six_a","six_b"):
                    self.assertEqual(w.moments(c)[k],0)

    def test_primary(self):
        z = w.certify("3-full-2-0")
        self.assertTrue(z["ok"],z)
        self.assertGreater(z["minimum"],0.)
        self.assertLess(z["clock_bound"],4.)
        self.assertGreater(z["lower"],0.)
