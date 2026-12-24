import unittest
import numpy as np
from . import galactic as g


class Galactic(unittest.TestCase):
    def test_hernquist_sphere(self):
        # The input family uses 1+r/b, so use rho=M/(2 pi b^3 x (1+x)^3).
        b,m=3.,1e10
        model=([],[(m/(2*np.pi*b**3),1,1,4,b,0)])
        r,z=8.,-2.
        a=g.force(model,r,z,24)
        s=np.hypot(r,z)
        np.testing.assert_allclose(a,-g.G*m*np.array([r,z])/(s*(s+b)**2),rtol=1.e-9)
        np.testing.assert_allclose(g.force(model,r,0.,24)[1],0.,atol=1.e-12)

    def test_projection(self):
        self.assertAlmostEqual(g.shift(g.model("PJM17_best"),0,10,3,20000,24)[0],0.,places=8)
        lon,lat=g.direction()
        self.assertGreater(lat,40)
        self.assertLess(lat,60)
        self.assertLess(lon,30)
