import unittest
from fractions import Fraction as F
from . import mirror as m


class OneBox(unittest.TestCase):
    def test_equal_odds(self):
        for name in m.SYMMETRIC:
            for n in range(5):
                for k in range(4):
                    d = m.direct(name, n, k)
                    self.assertEqual(d["ordinary"], 0)
                    self.assertEqual(d["suffix"], 0)
                    self.assertEqual(d["prefix"], 0)
                    self.assertEqual(d["history"], m.delta(name, n)*m.delta(name, k))
                    self.assertEqual(d["majority"], d["history"])

    def test_short(self):
        self.assertEqual(m.direct("sharp", 1, 1)["history"], F(9, 16))
        self.assertEqual(m.direct("perfect", 1, 1)["history"], 1)
        self.assertEqual(m.direct("fair", 2, 2)["history"], 0)

    def test_plateau(self):
        self.assertEqual(m.delta("sharp", 1), m.delta("sharp", 2))
        self.assertGreater(m.delta("sharp", 3), m.delta("sharp", 2))

    def test_asymmetry(self):
        for key in ("biased", "offset"):
            self.assertGreater(m.direct(key, 3, 3)["suffix"], 0)
