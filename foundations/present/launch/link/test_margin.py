import unittest
from itertools import product
from .cadence_study import cohort
from .margin_study import witness


class MarginTest(unittest.TestCase):
    def test_strata(self):
        self.assertEqual(cohort("1",210,"full"),"half")
        self.assertEqual(cohort("1",209,"half"),"half_start")
        self.assertEqual(cohort("1",209,"full"),"reserved")

    def test_tie_and_flip(self):
        self.assertIsNone(witness([[0]],[[4]],[0],0))
        self.assertEqual(witness([[0]],[[2]],[0],0),[1])
        self.assertIsNone(witness([[0]],[[2]],[0],1))
        self.assertEqual(witness([[0]],[[1]],[0],1),[1])
        self.assertEqual(witness([[0]],[[0]],[0],0),[0])

    def test_multiple_competitors(self):
        good,bad=[[0,1],[1,-1],[0,2]],[[2,1],[-1,-1]]
        def d(x,table):
            return min(max(abs(a-b) for a,b in zip(x,y)) for y in table)
        for x in product(range(-2,3),repeat=2):
            for q in (0,1):
                want=any(d(y,bad)+q<=d(y,good) for y in
                         product(*[range(i-1,i+2) for i in x]))
                y=witness(good,bad,x,q)
                self.assertEqual(want,y is not None)
                if y is not None:
                    self.assertLessEqual(d(y,bad)+q,d(y,good))
