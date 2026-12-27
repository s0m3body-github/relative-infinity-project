"""An internal record can control the next collision only through accessible couplings."""
import unittest
import numpy as np
from . import loop as l


class Loop(unittest.TestCase):
    def test_channel(self):
        for a in (1., 0., .3+.6j, -.4j):
            np.testing.assert_allclose(l.spin(a, 0), l.ZERO, atol=1e-14)
            np.testing.assert_allclose(l.spin(a, 4), np.linalg.matrix_power(l.rotation(a), 4)@l.ZERO,
                                       atol=1e-14)
            self.assertAlmostEqual(l.spin(a, 12)[0], 0.)

    def test_blind_feedback(self):
        rows = l.intervene("far-55-both", 1)
        self.assertAlmostEqual(rows["idle"]["gap"], 0.)
        self.assertGreater(abs(rows["quadrature"]["gap"]), 1.e-7)
        self.assertAlmostEqual(rows["dephased"]["gap"], 0.)
        self.assertLess(rows["error"], 1e-10)

    def test_classical_flow(self):
        for x, y in ((0., 0.), (.6, 0.), (.02, .04), (1., 1.)):
            for fault in (0., .001, .5):
                for v in (0., .5, 1.):
                    z = l.flow(x, y, 128, v, fault, .01)
                    self.assertLess(z["error"], 1e-12)
                    if v == 0:
                        self.assertAlmostEqual(z["accuracy"], .5)

    def test_repeated_spin(self):
        for n in (1, 2, 8):
            self.assertAlmostEqual(l.flow(1., 0., n, 1., 0., 0.)["accuracy"], 1-.5**(n+1))
