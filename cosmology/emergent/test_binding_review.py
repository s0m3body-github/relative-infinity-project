"""Controls for the weak response and the independent slope estimates."""
import unittest
import numpy as np
from . import binding_review as r


class Review(unittest.TestCase):
    def test_constant_source(self):
        h,p = r.first_field(np.ones(128*24),24)
        np.testing.assert_allclose(h,-1.,rtol=0.,atol=1.e-13)
        np.testing.assert_allclose(p,0.,rtol=0.,atol=1.e-13)

    def test_one_harmonic(self):
        k = 6*np.pi/128.
        x = np.arange(128*24)/24
        h,p = r.first_field(np.cos(k*x),24)
        gain = -1/(1+(k*r.c.SPEED/r.c.OMEGA)**2)
        np.testing.assert_allclose(h,gain*np.cos(k*x),rtol=0.,atol=1.e-13)
        np.testing.assert_allclose(p,-k*gain*np.sin(k*x),rtol=0.,atol=1.e-13)

    def test_charge_normalization(self):
        x = np.arange(-64*24,64*24)/24
        for a in (.6,.85):
            self.assertAlmostEqual(r.bare(x,a).sum()/24,4*np.sin(a),places=11)

    def test_common_source_shape(self):
        # A fixed shape multiplied by the mass protects the shared clock ratio.
        y = r.weak(128,24,.002,common=True)
        self.assertLess(abs(y["colocated"]),1.e-10)
        self.assertLess(y["weight"],0.)
        self.assertGreater(y["independent"],0.)
