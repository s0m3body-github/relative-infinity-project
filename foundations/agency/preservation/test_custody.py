from fractions import Fraction as F
import unittest

from .custody import plan, live, replay, HALF


class Custody(unittest.TestCase):
    def test_saturation(self):
        for h in range(1, 5):
            self.assertEqual(live(0, 8, h), 0)
        self.assertEqual(live(4, 6, 1), F(7, 8))
        self.assertEqual(live(5, 6, 1), 1)

    def test_terminal_send(self):
        z = plan((2, 8), (8, 8), 1, F(3, 4), True)
        self.assertEqual(z["tree"], "send")
        self.assertEqual(z["live"], 0)
        self.assertEqual(z["strength"], F(3, 4))
        self.assertGreater(z["score"], HALF)
        self.assertEqual(z["erased"], HALF)

    def test_issued_tie(self):
        a, b = (2, 8), (8, 8)
        self.assertEqual(plan(a, b, 1, F(1, 4), True)["tree"], "keep")
        for route, live_mass in (("send", 0), ("keep", HALF)):
            z = replay(a, b, 1, HALF, route)
            self.assertEqual(z["strength"], HALF)
            self.assertEqual(z["live"], live_mass)

    def test_informed(self):
        for p in (F(0), F(1)):
            for copy in (False, True):
                z = plan((6, 6), (8, 8), 2, p, copy)
                self.assertEqual(z["tests"], 0)
                self.assertEqual(z["strength"], z["told"])

    def test_disconnected(self):
        v = replay((6, 6), (8, 8), 1, HALF, ("keep", "send"))
        self.assertEqual(v["strength"], F(23, 32))
        self.assertEqual(v["tests"], 1)
