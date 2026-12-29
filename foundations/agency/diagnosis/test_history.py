from fractions import Fraction as F
import unittest

from .history import history, score, posterior_change


class TemporalEvidence(unittest.TestCase):
    def test_middle(self):
        for mode in ("full", "life", "hit", "mute"):
            u = F(4, 5)
            row = history(mode, u, F(1, 2), 3)
            self.assertEqual(row["edges"], row["adaptive"])
            self.assertEqual(row["fixed"], row["adaptive"])
            self.assertEqual(posterior_change(mode, u) > 0, mode != "mute")

    def test_identical(self):
        p = F(2, 5)
        for u in (F(0), F(1)):
            self.assertEqual(score("full", u, p, (0, 1, 1), True), 1-p)
        self.assertEqual(score("full", F(4, 5), p, (0, 1), True), 1-p)

    def test_more_time(self):
        u, p = F(499, 500), F(1, 2)
        row = history("full", u, p, 4)
        self.assertGreater(row["edges"], p)
        self.assertGreaterEqual(row["adaptive"], row["edges"])
        self.assertGreaterEqual(row["adaptive"], row["fixed"])
