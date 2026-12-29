from fractions import Fraction as F
import unittest

from .contacts import H, law, correlation, echo, score, swap, audit, recover


class Contacts(unittest.TestCase):
    def test_blind(self):
        for p in (F(0), H, F(1)):
            for rate in (F(0), H, F(1)):
                self.assertEqual(law(p, rate), law(p, rate, preset=True))
                self.assertEqual(sum(law(p, rate).values()), 1)
        for p in (F(0), F(1)):
            self.assertEqual(correlation(p, F(1)), correlation(p, F(0)))
        self.assertIsNone(recover(echo(F(0), F(1), (H, H), "parities")))

    def test_two_replies(self):
        a = swap(H, F(0), F(1))
        self.assertEqual(a["single"], H)
        self.assertEqual(a["parities"], F(35, 64))
        self.assertEqual(a["cross"], F(33, 64))
        self.assertEqual(a["remote"], F(34, 64))
        self.assertEqual(a["direct"], F(9, 16))
        self.assertGreaterEqual(a["fork"], a["parities"])
        self.assertEqual(a["duplicate"], H)
        self.assertEqual(audit(H, F(0), F(1))["flags"], [])

    def test_alternative_witnesses(self):
        for rates in ((H, H), (H, F(0)), (F(1), F(0))):
            a = echo(H, F(1), rates, "parities")
            self.assertEqual(recover(a), F(1, 4))
            self.assertEqual(score(a, a), H)
