from fractions import Fraction as F
import unittest

from .bridge import transit, lifetime, STATION
from .contacts import H


class Intervention(unittest.TestCase):
    def test_lost_returns(self):
        self.assertEqual(STATION, F(7, 8))
        self.assertEqual(transit((1, 8), 1), {})
        self.assertLess(sum(transit((4, 6), 0).values()), 1)
        self.assertEqual(lifetime((1, 8), 3, H, True, False, H, 1)["learn"][0], 0)

    def test_redraw(self):
        for w in (F(0), H, F(1)):
            for fee in (1, 3):
                z = lifetime((6, 6), 3, H, True, True, w, fee)
                self.assertLessEqual(z["redraw"], z["matched"])
                self.assertGreaterEqual(z["learn"][0], z["matched"])
                if w != H:
                    self.assertEqual(z["learn"][0], z["matched"])
                self.assertLessEqual(z["matched"], z["skip"][0])
