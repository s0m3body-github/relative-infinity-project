"""Continuum interpolation and mixture tests with known counterexamples."""
import unittest
import numpy as np
from . import mixture as m


class Mixture(unittest.TestCase):
    def test_chord(self):
        x = np.arange(-3,4)
        def value(t):
            return np.maximum(t-.1,0)*2,np.maximum(t+.4,0)
        a,b = value(x)
        err = m.guard(a+b)
        for t in np.linspace(-2.,2.,101):
            i = min(len(err)-1,int(t+2))
            u,v = value(t)
            self.assertLessEqual(abs(u-v-np.interp(t,x,a-b)),err[i])

    def test_negative_sign_and_scale(self):
        # Each column is a shell. Only a mixture reaches both signed readings.
        y = np.array([1.,-2.])
        e = np.array([.01,.01])
        x = np.array([[1.,1.,0.,0.],[0.,0.,-1.,-1.]])
        err = np.zeros((2,3))
        q = m.bound(x,err,y,e)
        self.assertAlmostEqual(q["necessary"],2.98,places=7)
        self.assertAlmostEqual(q["strength"],2.98,places=7)
        self.assertEqual(m.single(x,err,y,e).tolist(),[1])
        self.assertEqual(m.single(x[:,:2],err[:,:1],y,e).tolist(),[])

    def test_grid(self):
        self.assertLess(m.EDGES[1],.047)
        self.assertEqual(m.EDGES[-2],1.024)
        self.assertGreater(m.EDGES[-1],1.024)
        self.assertTrue(np.all(np.diff(m.EDGES)>0))

    def test_measured(self):
        z = m.transfer.ARCHIVE["results"]["corrected"]
        self.assertEqual(z["miss"],[17,19,21])
        self.assertEqual(z["mismatch"],[21])
