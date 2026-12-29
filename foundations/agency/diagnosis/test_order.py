from fractions import Fraction as F
import unittest

from .order import scores


class Ordering(unittest.TestCase):
    def test_first_gap(self):
        p = F(4999, 10000)
        end = scores("hit", F(1, 2), p, (0, 2))
        all_three = scores("hit", F(1, 2), p, (0, 1, 2))
        self.assertLess(all_three["positive"], end["adaptive"])
        for criterion in ("positive", "fixed", "adaptive"):
            self.assertGreaterEqual(all_three[criterion], end[criterion])

    def test_match(self):
        for u in (F(0), F(4, 5), F(1)):
            for mode in ("full", "life", "hit", "mute"):
                row = scores(mode, u, F(1, 2), (0, 1, 2))
                self.assertEqual(row["adaptive"], row["positive"])
                self.assertEqual(row["adaptive"], scores(mode, u, F(1, 2), (0, 2))["fixed"])
