from collections import Counter
import unittest

from . import joint, carry


class Neighbours(unittest.TestCase):
    def test_slices_preserve_condition(self):
        law = Counter({(2, 1): 3, (3, 0): 2, (2, 0): 1})
        r = joint.describe(law, (2, 0))
        self.assertEqual(r["given_next"]["upper"], 1.)
        self.assertEqual(r["given_next"]["ways"], "3")
        self.assertEqual(r["given_previous"]["lower"], .25)
        self.assertEqual(r["given_previous"]["ways"], "4")
        self.assertLess(r["correlation"], 0)

    def test_packing(self):
        s = carry.scores((1, 0, 0, 0), (0, 1, 0, 0), "joint")
        self.assertEqual([divmod(x, carry.BASE) for x in s], [(0, 0), (1, 1), (0, 1), (1, 0)])
