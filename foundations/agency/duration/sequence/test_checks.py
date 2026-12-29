from fractions import Fraction
import unittest

from . import checks


class Crosschecks(unittest.TestCase):
    def test_move_a_previous_match(self):
        # The second source has only one possible match. First fit would lose it.
        left = [(2, 4, 8), (1, 4, 8)]
        right = [(1, 4, 8), (3, 4, 8)]
        self.assertEqual(checks.maximum(left, right, 1), 2)
        self.assertEqual(checks.maximum(left, right, 0), 1)
        self.assertEqual(checks.maximum(left, right[:1], 1), 1)
        self.assertEqual(checks.maximum(left, right[::-1], 1), 2)

    def test_all_or_nothing(self):
        self.assertEqual(
            checks.mean_tail([Fraction(1, 2), 0, Fraction(1, 2)], 2), Fraction(1, 2)
        )
        self.assertEqual(checks.mean_tail([0, 1, 0], 1), 1)
        self.assertEqual(checks.mean_tail([0, 1, 0], 2), 0)

    def test_enumerated_chances(self):
        self.assertEqual(
            checks.probabilities([4, 3, 2, 1], 2),
            [0, 0, Fraction(1, 6), Fraction(1, 2), Fraction(1, 3)],
        )
        self.assertEqual(checks.probabilities([4, 3, 2, 1], 4), [0, 0, 0, 0, 1])
