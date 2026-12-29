from fractions import Fraction as F
import unittest

from .line import joint, residual, match, audit, worlds


class Orientation(unittest.TestCase):
    def test_blind(self):
        for r in (-1, F(0), F(7, 8), 1):
            t = joint((F(1), F(1)), (F(-1), F(1)), r)
            self.assertEqual(match(t), (1+abs(r))*F(1, 2))
            self.assertEqual(residual(t, 0), 0)
            self.assertEqual(residual(t, 1), 0)

    def test_storage(self):
        result = audit(worlds()["a0"])
        self.assertGreater(result["blank"], result["twice"])
        self.assertGreaterEqual(result["optimum"], result["blank"])
        self.assertEqual(result["erased"], F(1, 2))
        self.assertEqual(result["blank"], result["one"])
        self.assertEqual(result["flags"], [])

    def test_unrelated(self):
        t = joint((F(-1), F(0)), (F(1), F(1)), F(0))
        self.assertEqual(match(t), F(1, 2))
