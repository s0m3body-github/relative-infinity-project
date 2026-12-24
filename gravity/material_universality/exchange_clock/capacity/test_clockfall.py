import unittest

import numpy as np
from . import clockfall as f
from . import walk as w


class JointClock(unittest.TestCase):
    def test_uniform_gate(self):
        x = w.start(3, np.array([.01, .31]), 16, (1, 1j))
        for sign in (-1, 1):
            a = w.pulse(x, sign*.25, 1, 16)
            b = w.pulse(x, np.full(x.shape[:2], sign*.25), 1, 16)
            np.testing.assert_allclose(a, b, atol=1.e-14)

    def test_phase_and_impulse(self):
        for law in f.LAWS:
            x = f.trace(128, .15, 1/64, law, 16, .37, reverse=True)
            self.assertLess(x["analytic_error"], 1.e-10)
            self.assertAlmostEqual(x["records"]["first"][0], f.work(.15, law)/.15,
                                   delta=1.e-10)
            self.assertAlmostEqual(x["records"]["lift"][0],
                (f.work(.15+f.GAP/2, law)-f.work(.15-f.GAP/2, law))/f.GAP, delta=1.e-10)
            self.assertLess(x["records"]["norm"][0], 1.e-11)
            self.assertGreater(x["records"]["fall"][0], 0.)
            self.assertLess(x["records"]["motion"][0], 1.)
        with self.assertRaises(ValueError):
            f.reduce([])

    def test_matched_mass(self):
        self.assertAlmostEqual(f.work(.3,"inertia"), np.tan(.3))
        self.assertAlmostEqual(f.work(.3,"compensated")+f.work(.3,"inertia"), .6)
