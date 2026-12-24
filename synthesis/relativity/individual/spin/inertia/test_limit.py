"""Controls for the J0651 spin-inertia comparison."""

import unittest
from fractions import Fraction as F
import numpy as np
from . import limit as a


class Limits(unittest.TestCase):
    def test_spherical_shells(self):
        shells = [(F(i, 100)**3, F(i, 100)) for i in range(1, 101)]
        lo, hi = a.shells(shells, F(0))
        self.assertTrue(lo < F(2, 5) < hi)
        self.assertEqual(a.shells([(F(1), F(1))], F(0)), (0, F(2, 3)))

    def test_inertia_and_angular_feedback(self):
        physical = a.profiles()
        for row in physical.values():
            self.assertLess(row["lower"], row["archived"])
            self.assertLess(row["archived"], row["upper"])
        self.assertLess(physical["577"]["upper"], 0.07)
        self.assertLess(a.K2, 0.205)
        for state in a.c.PAIR:
            x, y, R, H = [a.I(F(z)) for z in state[:4]]
            f1, f2 = a.feedback(x, y, R, H)
            _, _, old, _ = a.r.vector(np.array([state]), "577")
            self.assertAlmostEqual(float(((f1 + f2)/5).high), old[0], places=11)

    def test_extremal_companion(self):
        for alpha in (F(2, 3), F(3, 5)):
            for real, imag in ((0.8, -0.5), (0.25, 0.8)):
                w = 3 + float(alpha) * complex(real, imag)
                z = a.I(F(real)), a.I(F(imag))
                v = a.power(a.I(alpha), (z[0].b, max(-z[1].a,z[1].b))) / a.U
                for direction in (1, -1, 1j, -1j, w/abs(w)):
                    self.assertLessEqual(abs(w+(1-float(alpha))*direction)**2/16, v)
                self.assertAlmostEqual(v,(abs(w)+1-float(alpha))**2/16, places=10)

    def test_ratio_threshold(self):
        u = a.U
        self.assertEqual(a.ratio(3*u//4, u//4), u)
        self.assertLess(a.ratio(3*u//4, u//8), u)
        self.assertGreater(a.ratio(3*u//4, u//3), u)
        self.assertEqual(a.required(3*u//4, u//8, u//2), u//4)
        self.assertEqual(a.required(3*u//4, u//3, u//2), 0)

    def test_known_overlap_control(self):
        for state in a.c.PAIR:
            new = a.point(state, a.K1, a.K2)
            self.assertLess(new["ratio"], 1.)
        self.assertGreater(a.point(a.c.PAIR[1], 0.2, 0.2)["ratio"], 1.)
