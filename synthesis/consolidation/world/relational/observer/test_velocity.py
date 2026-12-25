import unittest
from fractions import Fraction as F
from . import velocity as c


class Enclose(unittest.TestCase):
    def test_one(self):
        a,b = c.population(F(1))
        self.assertLessEqual(a,c.U//4)
        self.assertGreaterEqual(b,c.U//4)
        self.assertLess(b-a,200)

    def test_before_and_after(self):
        for s in (F(999,1000),F(1001,1000)):
            l,h,done = c.bound(F(1),s,2)
            self.assertFalse(done)
            self.assertGreater(l,0)
            self.assertLess(h,c.U//2)
            l,h,done = c.bound(F(1),s,15)
            self.assertTrue(done)
            self.assertEqual(l>0,s>1)

    def test_critical_not_forced(self):
        with self.assertRaises(ValueError):
            c.bound(F(1),F(1),6)

    def test_small(self):
        for k in (0,1):
            for t in (0,4,12):
                z = c.compute(128,t,k)
                self.assertEqual(z["flags"],[])
                if t==12:
                    self.assertEqual(z["count"],1)
