"""Preserve the bare exact map and test its field extension at finite amplitude."""
import unittest
import numpy as np
from . import reciprocal_null as q


class Null(unittest.TestCase):
    def test_map(self):
        x,z,h,w = q.state("AB",.05,24,0.,.20)
        np.testing.assert_allclose(z[:,0],z[:,1].conj(),atol=2.e-12)
        np.testing.assert_allclose(np.sum(abs(z)**2,axis=(1,2))/24,
                                   4*np.array(q.b.TYPES["AB"]),atol=1.e-9)
        self.assertGreater(abs(h[len(h)//2]),.01)

    def test_centre(self):
        t = 4.
        x,z,h,w = q.state("XC",.15,24,t,.20)
        u = z[:,:,len(x)//2].sum(axis=1)
        p = q.orig.primitive(t,.20,q.K)
        np.testing.assert_allclose(u/abs(u),np.exp(-1j*p*w),atol=2.e-13)

    def test_free_limit(self):
        x,z,h,w = q.state("AC",0.,24,2.,.20)
        target = q.orig.transformed(x,q.b.TYPES["AC"],2.,.20,q.K)
        np.testing.assert_allclose(z,target,atol=1.e-9)
        self.assertLess(float(abs(h).max()),1.e-12)
