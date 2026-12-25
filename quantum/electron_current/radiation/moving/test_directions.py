"""Checks on the bound for unmeasured lattice orientations."""
import unittest
from fractions import Fraction as F
import numpy as np
from . import directions as d


class DirectionsTest(unittest.TestCase):
    def test_exact_bounds(self):
        for i in range(3):
            for j in range(2):
                result = d.bound(i,j)
                self.assertEqual(result["flags"],[])
                self.assertLess(F(result["z_upper"]),F(1,10))

    def test_adverse_pitch(self):
        self.assertIn("axis",d.bound(2,0,1)["flags"])
        self.assertIn("axis",d.bound(0,1,1)["flags"])

    def test_signed_velocity(self):
        n = np.array([[0.,1.,0.],[0.,-1.,0.],[.6,0.,.8]])
        for i in range(3):
            g,p,e,axis = d.solve(i,1,n)
            self.assertLess(e,1.e-11)
            self.assertAlmostEqual(g[0],axis,delta=1.e-12)
            np.testing.assert_allclose(p[0],-p[1],atol=1.e-12)
            self.assertLess(g[2],axis)
