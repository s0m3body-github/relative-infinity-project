from fractions import Fraction as F
import unittest

from .reserves import channels, search, survey, BENEFIT


class Reserves(unittest.TestCase):
    def test_equal_survival_record(self):
        z = survey(6, 4, 6)
        self.assertEqual(z["joint"]["survival"], F(7, 8))
        self.assertGreater(z["joint"]["value"], z["wait"])
        self.assertEqual(z["mute"]["value"], z["wait"])
        self.assertEqual(z["joint"]["selection"], 0)

    def test_no_access(self):
        p = channels(6, 6, 5)
        self.assertEqual(search(p, "mute", BENEFIT)["value"], F(1, 2))
        self.assertEqual(search(p, "both", F(0))["value"], F(1, 2))

    def test_separate_destination(self):
        p = channels(3, 1, 1)
        self.assertEqual(search(p, "both", BENEFIT)["value"], 0)
