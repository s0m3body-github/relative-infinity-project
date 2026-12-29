from fractions import Fraction as F
import unittest

from .line import worlds
from .roles import assess, symmetric


class Roles(unittest.TestCase):
    def test_interior_maximum(self):
        v, _, z = symmetric([(F(1), F(1)), (F(-1), F(1))])
        self.assertEqual((v, z), (F(3, 4), F(1, 2)))

    def test_roles(self):
        result = assess(worlds()["a0"])
        self.assertGreater(result["joint"], result["symmetric"])
        self.assertGreaterEqual(result["symmetric"], result["identical_thresholds"])
        self.assertEqual(result["flags"], [])
