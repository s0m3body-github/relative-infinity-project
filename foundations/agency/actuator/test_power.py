from fractions import Fraction as F
import unittest

from .power import direct, fifth, replay
from .fourth import branch
from .budget import Case, mass, total


class Power(unittest.TestCase):
    def test_histories(self):
        for j,fee,loop in ((8,0,1),(6,1,0),(2,3,1)):
            case = Case(j,fee,loop)
            tree = direct(j,fee,loop)
            for n in range(1,5):
                z = (8,8)
                row = case.row(z,n)
                self.assertEqual(row["active"][0],F(tree(z,n,(1,1,1,1)), total(n)))
                audit = replay(case,z,n)
                self.assertEqual(row["available"][0],audit["correct"])
                self.assertLessEqual(audit["replaced"],audit["correct"])
                self.assertLessEqual(audit["replaced"],row["skip"][0])

    def test_cost(self):
        self.assertEqual(fifth((7,6),0,1,0),mass((7,6),1))
        self.assertEqual(fifth((8,8),4,0,5),0)
        self.assertGreater(fifth((8,8),5,0,5),0)

    def test_excess(self):
        for j in (2,4,6,7,8):
            c = Case(j,0,0)
            for n in range(1,6):
                row = c.row((8,8),n)
                if n<5 or j==8:
                    self.assertEqual(row["active"][0], row["available"][0])
                else:
                    self.assertGreater(row["active"][0], row["available"][0])

    def test_four_returns(self):
        for j in (2,4,6,7,8):
            c = Case(j,0,1)
            row = c.row((1,3),4)
            gap = row["active"][0]-row["available"][0]
            self.assertEqual(gap>0,j!=8)
            self.assertEqual(branch(j,1,(1,3))[0],gap)
            self.assertEqual(branch(j,0,(1,3))[0],0)
