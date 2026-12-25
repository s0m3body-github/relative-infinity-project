"""Falsifiable algebra and failure controls for the proposed preparation design."""
import unittest
import numpy as np
from . import grid


class Design(unittest.TestCase):
    def test_radius_gap(self):
        for m in (2,3,7,8,16,64,127):
            p,h = grid.layout("radius",m)
            s = -p*h+1j*p*p
            self.assertGreaterEqual(grid.minimum(s)[0]+1e-14,1/(np.sqrt(2)*m))
            self.assertAlmostEqual(abs(s[1]),1/m)

    def test_uniform_exact(self):
        for m in (2,3,8,16,64):
            p,h = grid.layout("uniform",m)
            self.assertAlmostEqual(grid.minimum(-p*h+1j*p*p)[0],np.sqrt(m-1)/m**2)

    def test_swap_including_endpoints(self):
        for m in (2,8,32):
            p,h = grid.layout("angle",m)
            np.testing.assert_allclose(np.roll(p,m),1-p,atol=2e-15)
            np.testing.assert_allclose(np.roll(h,m),-h,atol=2e-15)
            y = grid.difference(-p*h+1j*p*p)
            np.testing.assert_allclose(y,-2*h+1j*(2*p-1),atol=2e-15)
            self.assertAlmostEqual(grid.minimum(y,circle=True)[0],2*np.sin(np.pi/(2*m)))

    def test_joint_inverse_and_zero(self):
        p,h = grid.layout("angle",64)
        self.assertIsNone(grid.inverse(np.zeros_like(p),1e-10))
        for lam in (.18,.333,.48):
            y = lam*(-2*h+1j*(2*p-1))
            l,a,b = grid.inverse(y,1e-11)
            for x,z in zip((l,a,b),(lam,p,h)):
                np.testing.assert_allclose(x,z,atol=1e-14)

    def test_equal_error_is_ambiguous(self):
        self.assertEqual(grid.separation(2.,0.,1.),"overlap")
        self.assertEqual(grid.separation(2.,.1,1.),"open")
        self.assertEqual(grid.separation(3.,.1,1.),"disjoint")
