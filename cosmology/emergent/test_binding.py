"""Check the first integral and an independent charge perturbation."""
import unittest
from . import binding as b


class Binding(unittest.TestCase):
    def test_self_field_requires_energy(self):
        for name in ("first","both"):
            row = b.trial(name+"_zero_0.5_128_base")
            self.assertGreater(row["gradient"],0.)
            self.assertLess(row["boundary"],0.)
            self.assertGreater(row["D"],0.)
            self.assertAlmostEqual(row["D"],2*row["gradient"]-row["boundary"],places=10)
            self.assertLess(abs(row["closure"]),1.e-7)
            self.assertLess(row["stress_error"],1.e-7)

    def test_interaction_derivative(self):
        row = b.trial("second_one_0.5_128_base")
        self.assertGreater(row["interaction"],0.)
        self.assertLess(abs(row["closure"]),1.e-7)

    def test_independent_derivatives(self):
        row = b.branch({tag:b.trial("first_zero_0.5_128_"+tag)
                        for tag in b.variations("first")})
        self.assertLess(abs(row["energy_check"][0]),1.e-6)
        self.assertLess(abs(row["clock_difference"][0]),1.e-6)
