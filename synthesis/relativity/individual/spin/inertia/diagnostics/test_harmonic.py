"""Tests for nested brightness changes at a fixed shape and mass ratio."""
import unittest
import numpy as np
from . import harmonic as h


class Harmonic(unittest.TestCase):
    def test_only_training_rows_influence_coefficients(self):
        x=np.linspace(0,1,80,endpoint=False)
        z=np.cos(4*np.pi*x)
        B=np.stack([x,np.ones_like(x)],axis=1)
        w=np.ones_like(x)
        use=np.arange(len(x))%4!=0
        y=x+1+z*.01
        coef=h.fit(B,z[:,None],y,w,use)
        self.assertAlmostEqual(coef[-1],.01,places=10)
        y[~use]+=200
        w[~use]*=.03
        np.testing.assert_array_equal(coef,h.fit(B,z[:,None],y,w,use))

    def test_width_and_sign(self):
        phi=np.array([0.,.125,.25,.5])
        width=np.zeros_like(phi)
        np.testing.assert_allclose(h.mode(phi,width,2),[1,0,-1,1],atol=1.e-12)
        np.testing.assert_allclose(h.mode(phi,width+.5,2),0,atol=1.e-12)
        self.assertEqual(len(h.HELD),80)
        self.assertEqual(len(h.INPUT),100)
