import unittest
import numpy as np


class ReceiverTest(unittest.TestCase):
    def test_rayleigh_floor_and_limit(self):
        from .receiver import rice
        self.assertAlmostEqual(rice(0.,2.),np.sqrt(2*np.pi))
        self.assertAlmostEqual(rice(2.,.0001),2.,places=7)

    def test_recovered_shift(self):
        from .receiver import estimate
        t=np.linspace(-4,4,4001)
        packets=np.exp(-.5*((t[None,:]-np.array([.22,-.31])[:,None])/.5)**2)
        result=estimate(t,packets,.5)
        for value in result.values():
            np.testing.assert_allclose(value,[220.,-310.],atol=.01)

    def test_spectrum(self):
        from .receiver import check_phase
        rows=check_phase()
        self.assertEqual(len(rows),3)
        for row in rows:
            self.assertEqual(len(row["phase_residual_deg"]),44)
            self.assertLess(row["phase_rms_deg"],35.)
            self.assertLess(row["grid_gap_mhz"],.01)
