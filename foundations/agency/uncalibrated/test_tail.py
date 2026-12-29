from fractions import Fraction as F
import unittest

from .tail import STATES, matrices, verify, certify
from .reserve import rest
from ..receipts.bridge import transit


class Continuation(unittest.TestCase):
    def test_orders(self):
        full,open_gap = matrices()
        for z in STATES:
            self.assertEqual(full[z],transit(z,0))
            self.assertTrue(all(p<=full[z].get(k,0) for k,p in open_gap[z].items()))
            self.assertEqual(full[z],rest(z,F(0)))

    def test_fresh_comparison(self):
        for q in (F(0),F(1,1000)):
            out = verify(q,3)
            self.assertEqual(out["checks"],4)
        self.assertIn("verified",certify((8,8),2))
