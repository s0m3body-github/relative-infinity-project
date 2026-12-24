"""Independent predictions for the spatial probes and the historical echo windows."""
import unittest
import numpy as np
from scipy.integrate import trapezoid
from . import moment_link as m


class Moments(unittest.TestCase):
    def test_equal_derivative_different_force(self):
        B,K = np.array([m.bare(a) for a in m.ANGLES.values()]).T
        np.testing.assert_allclose(B[:3],[1.1487115833,.5685832164,.2159721583],atol=2.e-10,rtol=0.)
        self.assertAlmostEqual(K[1]-K[0],.4734310494,9)
        self.assertAlmostEqual(K[2],K[0],9)
        self.assertAlmostEqual((B[0]-B[2])/(B[0]-B[1]),1.61,2)

    def test_endpoint_is_singular(self):
        self.assertGreater(m.bare(.01)[0]*8*np.sin(.01),300.)

    def test_independent_frequency(self):
        for kind in ("bare","full","omit"):
            d = m.trial("A_"+kind+"_fine")
            self.assertLess(abs(d["M"]-d["E"]),1.e-6)
            self.assertAlmostEqual(d["Q"],2.4,7)
            self.assertAlmostEqual(d["curvature"]["clock"],d["curvature"]["dEB"],delta=2.e-5)
            if kind=="omit":
                self.assertLess(d["uniform"]["ratio"],.99)
            else:
                self.assertAlmostEqual(d["uniform"]["ratio"],1.,6)
                self.assertAlmostEqual(d["uniform"]["clock"],1.,6)

    def test_clock_window(self):
        for L in (48,96):
            for d in (0.,576.-2*L):
                U,V = m.integrals(d,L)
                self.assertGreater(U*V,(2*L)**2)
                self.assertAlmostEqual(U, trapezoid(1/np.cosh(np.linspace(d,d+2*L,10001)/384),dx=2*L/10000),5)
