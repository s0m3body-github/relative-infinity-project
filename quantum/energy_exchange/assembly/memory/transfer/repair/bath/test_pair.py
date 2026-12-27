"""Check sign, exact volumes and coherent versus discarded position."""
from fractions import Fraction as F
from unittest import TestCase
import numpy as np
from . import pair as p


class Pair(TestCase):
    def test_control(self):
        for v in (F(0), F(1), F(-1)):
            self.assertEqual(p.integrate(F(0), v)["entangled"], "0")

    def test_detector(self):
        self.assertAlmostEqual(p.negativity(np.eye(4)/4), 0.)
        self.assertAlmostEqual(p.negativity(p.state(0, 0, 0)), 0.)
        self.assertAlmostEqual(p.negativity(p.state(0, 0, 1)), .5)

    def test_closed(self):
        for v in (F(0), F(-1, 4), F(1, 2)):
            self.assertEqual(sum(r[1] for r in p.windows(v)), 1)
