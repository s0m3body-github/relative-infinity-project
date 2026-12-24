"""Keep the extra angular requirement separate from the wave identity."""
from fractions import Fraction as F
import unittest
from . import directions as d


class Directions(unittest.TestCase):
    def test_linear_family(self):
        for a in (F(0),F(1,120),F(1,48),F(-1,60)):
            z = d.moments(a)
            self.assertEqual(z["sum"],1)
            self.assertEqual(z["spatial"],0)
            self.assertEqual(z["length"],40*(a+F(1,24)))
            self.assertEqual(d.value(d.poly(),a),z["angular"])

    def test_two_requirements(self):
        self.assertNotEqual(d.moments(F(1,120))["angular"],0)
        for z in d.roots():
            self.assertLess(abs(z["angular"]),1.e-12)
            if z["admissible"]:
                self.assertGreaterEqual(z["smallest_bond"],0)
                self.assertGreater(z["smallest_factor"],0)
                self.assertLess(z["clock_bound"],4)
