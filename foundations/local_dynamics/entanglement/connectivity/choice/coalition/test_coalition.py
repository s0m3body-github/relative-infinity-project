import math
import unittest

from . import bounds, optimize


class Coalition(unittest.TestCase):
    def test_equal_and_unequal(self):
        for b, c, expected in ((0, 0, 0), (1, 0, 0), (.7, .3, 0), (.9, .3, .2),
                               (1, 1, 1), (2**-.5, 2**-.5, math.sqrt(2)-1)):
            table = bounds.construct(b, c)
            self.assertAlmostEqual(bounds.verify(table, b, c), expected)
            self.assertAlmostEqual(optimize.solve(b, c)["distance"], expected)
            self.assertEqual(optimize.solve(b, c, forbid=True) is not None, expected == 0)

    def test_incomplete_or_corrupt_joint_law(self):
        table = bounds.construct(.7, .6)
        table[0,0,0][1,1,1] += .01
        with self.assertRaises(ValueError):
            bounds.verify(table, .7, .6)
        del table[0,0,0]
        with self.assertRaises(ValueError):
            bounds.verify(table, .7, .6)
        with self.assertRaises(ValueError):
            bounds.construct(1.001, 0)
