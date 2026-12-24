import unittest
import numpy as np
from . import probe, guardfield as f


class GuardField(unittest.TestCase):
    def test_quadrature(self):
        for x in (np.array([.058,0.,.01]),np.array([.073,0.,.025])):
            np.testing.assert_allclose(f.tensor(x),probe.instrument(x,"fine"),atol=.001,rtol=1.e-6)

    def test_bound(self):
        rng = np.random.default_rng(16)
        a = rng.normal(size=(18,3))
        q = rng.normal(size=(18,3,3))
        q = (q+q.transpose(0,2,1))/2
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        value = a@n+n@q@n
        d = f.bound(a,q,value-.001,value+.001)
        self.assertGreaterEqual(d["cap"],-value[16]-1.e-10)

    def test_bands(self):
        for wide in (False,True):
            low,high = f.bands(wide)
            self.assertTrue(high[16]<0.)
            mask = np.ones(18,bool)
            mask[16] = False
            self.assertTrue(np.all(low[mask]<=0.))
            self.assertTrue(np.all(high[mask]>=0.))
