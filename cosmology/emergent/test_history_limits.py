"""Checks for the clock history comparison."""
import unittest
import numpy as np
from . import history_limits as a


class Histories(unittest.TestCase):
    def test_signed_limit_before_peak(self):
        target = np.array([0.,-2.,1.])
        bias = np.array([0.,3.,5.])
        coarse,mid,fine = [target+bias*h*h for h in (4,2,1)]
        x = a.refinement([coarse,mid,fine],target)
        self.assertAlmostEqual(x["limit_peak"][0],-2.)
        self.assertEqual(x["limit_peak"][1],1)
        self.assertAlmostEqual(x["coarse_limit_gap"],0.)
        self.assertEqual(x["order_ratio"],4.)

    def test_unavailable_grid(self):
        q = a.refinement([np.arange(20.),np.arange(20.)/2],np.arange(20.))
        self.assertNotIn("limit_peak",q)
        self.assertGreater(q["step_rms"],0.)

    def test_constant(self):
        q = a.refinement([np.ones(6)]*3,np.ones(6))
        self.assertEqual(q["model_rms"],0.)
        self.assertIsNone(q["order_ratio"])
