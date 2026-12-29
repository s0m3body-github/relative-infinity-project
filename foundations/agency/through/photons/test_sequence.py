from itertools import permutations
from unittest import TestCase
from math import sqrt
from .sequence import report, collect, ceiling, reduce_tape
from .overlap import bounds


class Prior(TestCase):
    def test_orders(self):
        for inputs in ((1,1,1,2),(1,1,2,2),(2,2,1,2)):
            for k in (0,1,2,4):
                records = []
                for order in permutations(inputs):
                    votes = [(x,x+48) for x in order]
                    r = report(votes,k)
                    self.assertAlmostEqual(r[0],r[3])
                    records.append(r)
                self.assertAlmostEqual(sum(x[1] for x in records),0)
                self.assertAlmostEqual(sum(x[0]-x[2] for x in records),0)

    def test_no_new_labels(self):
        row = report([(1,49),(2,50),(1,49)],1)
        self.assertEqual(row,(0,0,0,0,0,3))
        self.assertEqual(report([(1,0),(2,50)],2)[0],-.5)
        self.assertEqual(reduce_tape(collect([row]),.8)["fresh"],[0.,0.])

    def test_analytic(self):
        for high,low in ((.5,0.),(1.,.1),(8.,5.),(50.,47.)):
            upper = ceiling(high,low)
            self.assertGreaterEqual(upper,bounds(high,low)[0][-1][0])
        self.assertAlmostEqual(ceiling(1.,1.),0.)
