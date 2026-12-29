from fractions import Fraction as F
import unittest

from .finance import mix, front, sum_front, gap, compare, payable
from ..receipts.use import original


class Finance(unittest.TestCase):
    def test_equalized(self):
        p = front([(4, 1), (0, 3), (2, 1), (3, 0)])
        self.assertEqual(p, ((4, 1), (0, 3)))
        self.assertEqual(gap(p, (4,3)), F(4,3))
        self.assertEqual(mix(p, (4,3))[1], F(2,3))
        self.assertEqual(sum_front([p,p]), ((8,2),(0,6)))

    def test_previous(self):
        self.assertTrue(original())
        v = compare((2,4), 1, 1, False, False)
        self.assertGreater(v["blind"],v["adaptive"])
        self.assertEqual(v["one"],v["adaptive"])
        self.assertEqual(v["last"],v["first"])
        self.assertEqual(v["every"],v["count"])
        self.assertGreaterEqual(v["bit"],v["every"])

    def test_dead(self):
        self.assertEqual(payable((1,1),2,3,False,False,2), ((0,0),))
