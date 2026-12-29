from fractions import Fraction as F
import unittest

from .records import Number, law_row, fresh, compare, retention, access


class Records(unittest.TestCase):
    def test_exact_field(self):
        r = Number(0,F(1,2))
        self.assertEqual(2*r*r,Number(1))
        self.assertEqual((1+r)/(1-r),Number(3,2))
        self.assertTrue((1-r).positive())
        self.assertFalse((1-2*r).positive())

    def test_two_parities(self):
        for v,spread,total in [(F(1),0,F(13,8)),(F(4,5),F(64,3825),F(343,200))]:
            setting = (0,0,0,0)
            a = fresh(setting,(0,1,2,3),v)
            b = fresh(setting,(2,3,0,1),v)
            self.assertEqual(a[0],law_row(setting,v))
            self.assertEqual(a[1]-b[1],Number(spread))
            self.assertEqual(a[2],Number(total))
            self.assertEqual(a[2],b[2])

    def test_no_latch(self):
        row = compare((0,0,0,0),F(1))
        self.assertEqual(row["latch"]["0"],[["13/16","0"]]*2)
        self.assertEqual(row["latch"]["1"],[["0","0"],["-1/4","1/4"]])

    def test_independent_noise(self):
        self.assertEqual(retention((1,1,1,1),F(0),F(1)), (Number(),Number()))

    def test_alternate_coupling_and_tap(self):
        for v in (F(0),F(4,5),F(1)):
            self.assertEqual(access((1,0,1,0),v),
                             (Number(1),Number(1),Number(F(1,2))))
