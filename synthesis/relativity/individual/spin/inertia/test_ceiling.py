from fractions import Fraction as F
import unittest
from . import ceiling as z


class Ceiling(unittest.TestCase):
    def test_increasing_prompt_and_old_corner(self):
        value = z.prompt_maximum()
        self.assertAlmostEqual(float(value.low),9.064910171909803,places=10)
        for state in z.a.lim.c.PAIR:
            self.assertLess(z.a.quantities(state)["G"], float(value.low))

    def test_missing_weight_costs_two_displacements(self):
        # Base amplitude .8, total secondary share .1, three quarters known.
        bound = z.worst(z.I(F("0.81")),z.I(F("0.1")),z.I(F(1,4)))
        self.assertTrue(bound.contains(F("0.7225")))

    def test_original_survey_has_finite_width(self):
        self.assertTrue(z.a.p.L < z.a.p.C < z.a.p.H)
        self.assertGreater(z.a.p.H-z.a.p.C,0.5)

    def test_upper_corner_is_distinct_from_central_fit(self):
        row = z.upper_corner()
        self.assertTrue(row["optical"])
        self.assertTrue(row["gates"]["all"])
        self.assertFalse(row["gates"]["delayed"])
