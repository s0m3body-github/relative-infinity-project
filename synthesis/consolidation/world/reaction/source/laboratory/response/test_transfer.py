"""Two source geometries, one radial response, and identical pulse conventions."""
import unittest
import numpy as np
from . import transfer as t


class Transfer(unittest.TestCase):
    def test_strips_and_gauge(self):
        for z in (-.11,0.,.10):
            v = np.array([-.02,.02])+z
            w = np.array([1.,-1.])
            for b in (.01,.08,.20,1.024):
                u = t.primitive(v+.075,.054,b)-t.primitive(v-.075,.054,b)
                x,g = np.array(t.a.gauss4(v[0],v[1],240)).T
                def ell(y):
                    return np.maximum(1/np.hypot(y,.054)-1/b,0.)
                self.assertAlmostEqual(w@u,-g@(ell(x+.075)-ell(x-.075)),delta=2.e-6)

    def test_large_shell(self):
        rows = [t.layer(i,6,6) for i in range(8)]
        y = np.sum([q["values"] for q in rows],axis=0)
        np.testing.assert_allclose(y[:,-1],t.action.contributions(),atol=2.e-8,rtol=0.)
        np.testing.assert_allclose(y[:,:47],0.,atol=1.e-12)
        self.assertAlmostEqual(float(y[:,-1].sum()),.54662959,places=7)

    def test_common_scale(self):
        p = np.array([[1.,-1.],[-2.,2.],[0.,0.]])
        lo,hi = t.bands(p,np.array([2.,-4.,0.]),np.array([.5,.75,.1]))
        self.assertAlmostEqual(lo[0],1.625)
        self.assertAlmostEqual(hi[0],2.375)
        self.assertGreater(lo[1],hi[1])
        lo,hi = t.bands(p,np.array([2.,-4.,1.]),np.array([.5,.75,.1]))
        self.assertTrue(np.all(lo>hi))

    def test_prior(self):
        self.assertEqual(t.ARCHIVE["results"]["corrected"]["one_shell"]["priority"],[81])
        self.assertEqual(t.ARCHIVE["results"]["corrected"]["mismatch"],[21])
