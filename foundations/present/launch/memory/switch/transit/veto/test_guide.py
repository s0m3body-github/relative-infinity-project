import unittest

import numpy as np

from ...crossing import E0
from ...releases import matrix
from ..internal import Contact
from .guide import weights, B, G, exit_marks, motion


class GuideTest(unittest.TestCase):
    def test_derivatives(self):
        for n in range(2,8):
            w=weights(n)
            self.assertAlmostEqual(w@w,n)
            for k in range(n-1):
                self.assertAlmostEqual(w@(np.arange(n,dtype=float)**k),0.,places=9)
        np.testing.assert_allclose(weights(3),G)
        self.assertAlmostEqual(G@B,0.)
        with self.assertRaises(ValueError):
            weights(1)

    def test_relative_velocity(self):
        z=np.zeros((3,16))
        vel=np.array([B,G,np.ones(3)])*.0001
        g=np.tile(G,(3,1))
        out=motion(z,Contact(matrix("full")/4),512,np.ones(3),vel,vel,g)
        np.testing.assert_allclose(out.impulse,[0.,2*E0*.0001,0.],atol=1.e-9)
        self.assertLess(max(abs(out.defect)),1.e-7)

    def test_read_only_the_mode(self):
        np.testing.assert_array_equal(exit_marks(np.array([.5,-1.,-.51])),[0,-1,-1])
        x=np.tile(np.arange(16,dtype=float),(2,1))
        v=np.array([B,-B])*.001
        out=motion(x,Contact(matrix("full")/4),1024,np.ones(2),v,v,np.tile(G,(2,1)))
        self.assertGreater(np.max(abs(out.p[1]-out.p[0])),10)
        np.testing.assert_allclose(out.impulse[0],out.impulse[1],atol=1.e-7)
        np.testing.assert_allclose(out.x[0],out.x[1],atol=1.e-8)
