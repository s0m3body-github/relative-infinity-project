import unittest
import numpy as np
from . import mirror as m


class Reflection(unittest.TestCase):
    def test_domain(self):
        with self.assertRaises(ValueError):m.ramp(.02,32,14,2)
        for angle in m.ANGLES:
            for power in m.POWERS:
                # The coarsest grid and tallest box maximize the top angle.
                a=angle/1000
                theta,_=m.ramp(a,min(m.RES),max(m.BOX),power)
                self.assertLess(theta[-1],1.5)

    def test_exact_finite_map(self):
        # Independent dense diagonalization of the position-space unitary.
        for power in (0,1,2):
            a=.25
            angles,unit=m.ramp(a,8,2,power)
            mat=m.stream(angles,np.eye(2*len(angles),dtype=complex))
            np.testing.assert_allclose(mat.conj().T@mat,np.eye(len(mat)),atol=2.e-15)
            freq=-np.angle(np.linalg.eigvals(mat))
            positive=np.sort(freq[(freq>a)&(freq<1.5)])
            for j in range(3):
                value,vector=m.mode(angles,a,unit,j)
                self.assertAlmostEqual(a+unit*value,positive[j],places=10)
                np.testing.assert_allclose(mat@vector,np.exp(-1j*positive[j])*vector,atol=1.e-10)

    def test_flat_box(self):
        a=.3
        angles,u=m.ramp(a,10,5,0)
        for k in (1,3):
            y,v=m.mode(angles,a,u,k-1)
            self.assertAlmostEqual(np.cos(a+y*u),np.cos(a)*np.cos(k*np.pi/len(angles)),places=12)
        with self.assertRaises(ValueError):m.reduce([])

    def test_airy_direction(self):
        for power in (1,2):
            a=.35
            angles,u=m.ramp(a,48,14,power)
            first=m.mode(angles,a,u,0)[0]
            self.assertAlmostEqual(first,2.33810741*power**(2/3),delta=.02)
