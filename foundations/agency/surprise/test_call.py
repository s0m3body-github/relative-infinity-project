from fractions import Fraction as F
import unittest

from . import demand as d


class Task(unittest.TestCase):
    def test_intersection(self):
        self.assertEqual(d.envelope([(4,0),(2,4),(3,2),(4,1),(3,1)]),
                         ((4,1),(2,4)))
        self.assertEqual(d.crossings(((4,1),),((2,4),)),[F(2,3)])
        self.assertEqual(d.plus([((4,1),(2,4)),((4,1),(2,4))]),((8,2),(4,8)))

    def test_exact(self):
        x = d.Plans(14).contracts(2)
        self.assertEqual(d.crossings(x["skip"],x["full"]), [F(4117,4739)])
        self.assertEqual(d.crossings(x["skip"],x["old"]), [F(2069,2359)])
        self.assertEqual(x["old"],x["later"])
        self.assertEqual(x["bit"],x["full"])
        self.assertEqual(x["select"],x["write"])
        scores = [d.pay(x[k],2,F(7,8)) for k in ("skip","full","old")]
        self.assertEqual([x*262144 for x in scores],[114992,115229,114914])

    def test_relevance(self):
        y = d.Plans(14).contracts(1)
        self.assertEqual(d.crossings(y["skip"],y["bit"]),[F(6,7)])
        self.assertEqual(d.pay(y["old"],1,F(1)),F(15,32))
