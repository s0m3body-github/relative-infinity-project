from unittest import TestCase
from . import branch_clock as t


class Duration(TestCase):
    def test_anchors(self):
        for law in ("external", "update", "use", "contact"):
            z = t.trial(1, 1, 1, law, 0, 1, True)
            self.assertAlmostEqual(z["F"], 31/32)
            self.assertAlmostEqual(z["correct"], 1)
            self.assertEqual(z["steps"], 10)

    def test_rate(self):
        for law in ("external", "update"):
            v = t.trial(4, 4, 2, law, 1, 1, True)
            self.assertAlmostEqual(v["F"], (1 + (15/16)**(20 if law=="external" else 5))/2)

    def test_unused(self):
        for early in (False, True):
            v = t.trial(2, 1, 2, "contact", 1, 0, early, "bypass")
            self.assertAlmostEqual(v["F"], 1)
            v = t.trial(2, 1, 2, "contact", 1, 0, early, "extra")
            self.assertAlmostEqual(v["F"], (1+(15/16)**6)/2 if early else 1)
