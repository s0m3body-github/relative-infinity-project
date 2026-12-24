"""Test the complete transformed initial state and its central physical phase."""
import unittest
from . import null_clocks as n
import numpy as np


class Null(unittest.TestCase):
    def test_jacobian(self):
        p = np.linspace(-128.,128.,300)
        k = 2*np.pi/128
        calc = (n.primitive(p+.00001,.2,k)-n.primitive(p-.00001,.2,k))/.00002
        np.testing.assert_allclose(calc,np.exp(.2*np.cos(k*p)),atol=2.e-8,rtol=0.)

    def test_charge_and_symmetry(self):
        x = np.arange(-64*48,64*48)/48
        for A in (.2,-.2):
            z = n.transformed(x,n.m.PAIRS["matched"],0.,A,2*np.pi/128)
            np.testing.assert_allclose(z[:,0],z[:,1].conj(),atol=2.e-14)
            np.testing.assert_allclose(np.sum(abs(z)**2,axis=(1,2))/48,4*np.array(n.m.PAIRS["matched"]),atol=1.e-10)

    def test_phase_law(self):
        angles = n.m.PAIRS["base"]
        k = 2*np.pi/128
        t = np.arange(129)*.25
        taps = [n.transformed(np.array([0.]),angles,v,.2,k).sum(axis=1)[:,0] for v in t]
        phi = n.h.q.phase_trace(taps)
        np.testing.assert_allclose(phi,np.cos(angles)[:,None]*n.primitive(t,.2,k),atol=2.e-13,rtol=0.)

    def test_no_drive(self):
        x = np.arange(-96,96)/4.
        angles = n.m.PAIRS["base"]
        z = n.transformed(x,angles,0.,0.,.04)
        np.testing.assert_allclose(z,np.stack([n.c.profile(x,a,1.,1.) for a in angles]),atol=1.e-13)
