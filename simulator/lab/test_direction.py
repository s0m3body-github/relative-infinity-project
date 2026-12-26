"""Forecast controls for an emission law with a prescribed lifetime."""
from math import sqrt
import unittest

from .contracts import Beam
from .models import comoving, uniform_lab
from .observation import hemispheres, lifetime
from .solvers import gauss, simpson


class DirectionTest(unittest.TestCase):
    def test_equal_lifetime_resolved_angle(self):
        beam = Beam(1.418548, .000018, 399.01, .19)
        for method in (simpson, gauss):
            fractions = []
            for law in (comoving, uniform_lab):
                self.assertAlmostEqual(lifetime(beam, law, method).value, 566.01483748, places=7)
                pos, neg = [hemispheres(law(beam.gamma), method, sign) for sign in (1, -1)]
                self.assertAlmostEqual(pos["positive"], neg["negative"], places=10)
                self.assertAlmostEqual(hemispheres(law(1.), method, 1)["positive"], .5)
                fractions.append(pos["positive"])
            self.assertAlmostEqual(fractions[0], (1+sqrt(1-beam.gamma**-2))/2, places=10)
            self.assertAlmostEqual(fractions[1], .5)
            self.assertTrue(.34 < abs(fractions[1]-fractions[0]) < .36)

    def test_invalid_or_unresolved_partition_fails(self):
        with self.assertRaises(ValueError):
            hemispheres(comoving(1.), gauss, 0)
        with self.assertRaises(ArithmeticError):
            hemispheres(comoving(1.4), lambda f, n: 1., 1)
