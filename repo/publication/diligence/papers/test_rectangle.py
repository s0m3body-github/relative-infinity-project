"""Try to defeat the rectangle with edge-on boosts and errors at opposite ends."""
from fractions import Fraction as F
import unittest
from . import rectangle as r


class Geometry(unittest.TestCase):
    def test_strict_certificate(self):
        row = r.certificate()
        self.assertTrue(row["all_strict"])
        self.assertEqual(row["time_gap"], "1/25")
        self.assertEqual(row["cone_gap_squared"], "401/2500")
        self.assertFalse(r.certificate(width=5)["all_strict"])
        self.assertFalse(r.certificate(width=7)["all_strict"])
        self.assertFalse(r.certificate(error=F(1, 5))["all_strict"])

    def test_swap_required(self):
        self.assertTrue(r.challenges(0, .99999)["valid"])
        self.assertTrue(r.challenges(.99, -.001)["valid"])
        self.assertFalse(r.challenges(-.99, -.001)["valid"])
        self.assertTrue(r.challenges(-.99, -.001, orientation=-1)["valid"])
        # Timing proof must work for either sign of the boost transverse to the long side.
        self.assertGreater(r.challenges(0, -.99999)["gap"], .03999)
        self.assertFalse(r.challenges(0, .99999, error=.21)["valid"])

    def test_coverage_cost(self):
        rows = r.evidence()
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertGreaterEqual(row["power_floor"], .8)
            self.assertLessEqual(row["size_cap"], .05)
            self.assertEqual(row["total"], 2*row["per_orientation"])
            self.assertEqual(row["total"]/8760, row["per_hour_one_year"])
            self.assertLess(row["total"], row["square_total"])
