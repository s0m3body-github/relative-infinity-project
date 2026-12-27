"""An all-launch bound cannot be inferred merely from four corners."""
from fractions import Fraction as F
from unittest import TestCase
from . import drift as d


class Drift(TestCase):
    def test_domain(self):
        for v in (F(3, 4), F(1)):
            for offset in (-1, 0, 1):
                speed = v+F(offset, 4096)
                row = d.positions(speed)
                self.assertEqual(sum(row.values()), d.T*speed.denominator)
                self.assertGreater(min(row.values()), 0)

    def test_centre(self):
        for key in (43, 18, 34):
            row = d.box(key, F(0))
            self.assertEqual(row["body"][0], "1")
            if key == 43:
                self.assertAlmostEqual(row["low"], 1.374822845804987)
            if key == 34:
                self.assertEqual(row["low"], 0.)

    def test_uniform(self):
        row = d.box(43, F(1, 65536))
        self.assertGreater(row["low"], 1.)
        self.assertGreaterEqual(row["low"]+1e-12, row["union"])
