from fractions import Fraction as F
import unittest
from . import ask


class Ask(unittest.TestCase):
    def test_decision_from_payment(self):
        for price in (F(1, 16), F(1, 8), F(1, 4), F(1, 2)):
            buy, _ = ask.fit(price)
            self.assertEqual(len(buy), 6)
            for (_, left, right), action in buy.items():
                self.assertEqual(action == ask.AGAIN, price < F(1, 4) and left == right)

    def test_controls(self):
        rows = ask.experiment()
        self.assertEqual(rows["adaptive"], dict(success="7/8", extra="1/2", net="13/16"))
        for key in ("always", "never"):
            self.assertEqual(rows[key]["net"], "3/4")
        self.assertEqual(rows["swap"]["success"], "1/8")
        self.assertEqual(rows["swap"]["extra"], "1/2")
        self.assertEqual(rows["erase"]["success"], "1/2")
        self.assertEqual(rows["copy"]["success"], "1/2")
        self.assertEqual(rows["copy"]["extra"], "1")
        self.assertEqual(rows["preview_second"]["success"], "3/4")
        self.assertEqual(rows["preview_second"]["net"], "11/16")
        self.assertEqual(rows["cut"]["success"], "1/2")
        self.assertEqual(rows["longer"], rows["adaptive"])
