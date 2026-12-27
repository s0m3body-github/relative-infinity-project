from itertools import combinations
from unittest import TestCase
from . import cone as c


class Site(TestCase):
    def test_unknown_origin(self):
        hits = {(0,0),(2,1),(4,1),(6,0)}
        self.assertEqual(c.read(7,hits),3)
        self.assertEqual(c.read(7,{(3,3),(3,0)}),1)

    def test_outside(self):
        self.assertEqual(c.read(7,{(0,1),(6,1),(3,4)}),0)
        self.assertEqual(c.read(7,{(3,3)}),1)
        self.assertEqual(c.read(7,{(x,0) for x in range(7)}),7)

    def test_interventions(self):
        for n in range(1,8):
            for faults in combinations(range(n),min(n,2)):
                hits = {(i,t) for i in range(n) for t in range(n) if any(abs(i-j)<=t for j in faults)}
                self.assertEqual(c.read(n,hits),len(faults))
