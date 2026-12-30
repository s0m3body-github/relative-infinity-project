import unittest
from fractions import Fraction as F
from . import sealed as s


class Tapes(unittest.TestCase):
    def test_one_third_after_a_gate(self):
        law = s.gated(F(1, 4))
        self.assertEqual(law(((0, 0),), 0), F(1, 3))
        self.assertEqual(s.check(law, 2), dict(seeds=4, bits=2, policies=8))
        self.assertEqual(s.check(s.gated(F(1, 2)), 2)["seeds"], 6)
        self.assertIsNone(s.check(s.gated(F(1, 2)), 2)["bits"])

    def test_every_policy(self):
        for p, count in ((F(1, 4), 64), (F(1, 2), 8), (F(1, 3), 27), (F(0), 1)):
            row = s.check(s.loop(p), 3)
            self.assertEqual(row["seeds"], count)
            self.assertEqual(row["policies"], 128)

    def test_new_access(self):
        self.assertEqual(s.access(), dict(fresh="1/2", sealed="1/2", rewind="1", tap="1", fresh_tap="1/2"))
        with self.assertRaises(ValueError):
            s.check(lambda h, a: F(2), 2)
