"""Tests of an uninterrupted blank, body and reference interaction."""
import unittest
from math import pi
from . import revisit


class Return(unittest.TestCase):
    def test_return_and_transmission(self):
        for n in (0,3,15):
            predicted = revisit.continuation(n*pi/9)
            self.assertLess(predicted["potential"],0.)
            self.assertGreater(predicted["arrival"],6.5)
            self.assertLess(predicted["arrival"],8.)
        self.assertIsNone(revisit.continuation(pi)["arrival"])

    def test_vector_and_energy(self):
        for n in range(19):
            v = revisit.continuation(n*pi/9)
            self.assertAlmostEqual(sum(abs(z)**2 for z in v["mode"]),v["action"])
