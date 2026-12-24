"""Prediction controls for the angular constraint and the two wave calculations."""
import unittest
import numpy as np
from scipy.special import spherical_jn
from . import axial as w


class Axial(unittest.TestCase):
    def test_no_dipole_radiation(self):
        with self.assertRaises(ValueError):
            w.propagate(w.flat(80),1,np.array([.11]),"link")

    def test_regular_flat_solution_in_both_bases(self):
        k = np.array([.08,.24,.71])
        r = w.OUT
        u = r*spherical_jn(2,k*r)
        v = u/r+r*k*spherical_jn(2,k*r,derivative=True)
        for method in ("link","potential"):
            read,det = w.propagate(w.flat(4096),2,k,method)
            self.assertLess(det,1.e-10)
            np.testing.assert_allclose(read,(1j*k*u+v)/(1j*k*u-v),atol=5.e-5,rtol=0)

    def test_common_angular_stiffness(self):
        source = w.x.interior("early","count",1.3375)
        mesh = w.mesh(source,"count",2048)
        k = np.array([.04,.17,.33,.8])
        a,_ = w.propagate(mesh,3,k,"link")
        b,_ = w.propagate(mesh,3,k,"potential")
        c,_ = w.propagate(mesh,3,k,"vacuum")
        self.assertLess(max(abs(a-b)),.0002)
        self.assertGreater(max(abs(c-b)),.001)
        ab = w.rotation(source,"count",2048)
        self.assertLess(abs(ab["same"]["inertia"]/source["reference"]-1),1.e-5)
        self.assertGreater(ab["soft"]["shift"],ab["same"]["shift"])
        self.assertLess(ab["stiff"]["shift"],ab["same"]["shift"])
        self.assertLess(ab["soft"]["inertia"],ab["same"]["inertia"])

    def test_delay_and_reversal(self):
        z = w.solve(w.flat(2048),2)
        self.assertLess(z["det"],1.e-9)
        self.assertLess(z["reverse"],1.e-8)
        self.assertLess(z["delay_error"],.03)
