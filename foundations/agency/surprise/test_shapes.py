from fractions import Fraction as F
import unittest
from . import shapes as s


class Access(unittest.TestCase):
    def test_ambiguity_window(self):
        for r in (F(4117,4739), F(7,8), F(2069,2359)):
            free,paid,closed = s.two(r)
            self.assertTrue(paid>=free>=closed)
            if r==F(7,8):
                self.assertEqual([x*262144 for x in (free,paid,closed)],[114992,115229,114914])

    def test_debit(self):
        self.assertLess(max(s.two(F(1),2)),F(7,16))

    def test_compress(self):
        self.assertFalse(s.challenge(14,2)["flags"])
