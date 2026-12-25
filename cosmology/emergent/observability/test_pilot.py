"""A moving pair must exchange momentum with the controller and coast after exit."""
import unittest
import numpy as np
from . import hold, pilot as p


class Pilot(unittest.TestCase):
    def test_smooth(self):
        for j in (0.,.25,.75,1.):
            a,b = p.shape(j)
            self.assertAlmostEqual(b,0.)
            self.assertAlmostEqual(a,0. if j in (0.,1.) else 4/3)
        s,w = np.polynomial.legendre.leggauss(6)
        mean = sum(b*p.shape((i+(a+1)/2)/4)[0]/8 for i in range(4) for a,b in zip(s,w))
        self.assertAlmostEqual(mean,1.)

    def test_energy(self):
        x,v = np.array([-.65,.4,.7]),np.array([.012,0.,-.01])
        for e in (4.,64.):
            r = p.cross(x,v,np.full_like(x,e),e,32)
            self.assertLess(abs(r["J"]-e+r["in"]-r["out"]).max(),1.e-7)
            self.assertLess(abs(r["J"]-e+(r["v"]**2-v*v)/2).max(),1.e-10)
            self.assertLess(r["time"].max(),p.DEADLINE)
            self.assertGreater(abs(r["time"]-42.25).max(),1.e-8)
            self.assertGreater(abs(r["J"]-e).max(),1.e-8)
        r = p.cross(x,v,np.zeros_like(x),None,32)
        np.testing.assert_allclose(r["time"],42.25)
        self.assertLess(abs(r["in"]-r["out"]-(r["v"]**2-v*v)/2).max(),1.e-7)

    def test_prescribed_covariance(self):
        row = p.direct(None,512,0,4)
        self.assertEqual(len(row["pairs"]),10)
        self.assertEqual(row["pairs"][1][1],0.)
        self.assertEqual(row["late"],0)

    def test_symplectic(self):
        u = np.linspace(-1.,1.,41)
        for e in (None,4.,64.):
            q = p.tangent(u*hold.D,u*hold.V,e,24)
            self.assertLess(abs(q["full"]-1.).max(),1.e-7)
            self.assertGreater(q["area"].min(),.9)
