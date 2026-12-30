import unittest
from . import delivery as m


class Delivery(unittest.TestCase):
    def test_vote(self):
        self.assertEqual(m.vote(32,1,3),0)
        self.assertEqual(m.vote(32,31,3),1)
        self.assertEqual(m.vote(32,4,1),m.F(1,8))

    def test_fixed(self):
        for s in (0,1,3,5):
            for b in (0,1,3,5):
                self.assertEqual(m.after(5,s,b,True),m.enumerate_five(s,b))
                self.assertEqual(m.after(5,s,b,False),m.hyper(5,s,b))

    def test_extreme(self):
        self.assertEqual(m.after(32,32,8,True)[8],1)
        self.assertEqual(m.after(32,0,8,True)[0],1)

    def test_negative(self):
        r=m.design(m.F(3,4))
        self.assertLess(r["mean"],0.)
        self.assertIsNone(r["n"])
