from unittest import TestCase
from itertools import product

from .search import (initial, branches, search, CLASSES, ambiguous,
                     same_right, impossible)
from .ports import ISOLATED, CROSS
from .delay import step


class Search(TestCase):
    def test_preload(self):
        for x in range(3):
            self.assertEqual(len(branches(initial(2),0,x)),4)
        self.assertEqual(len(CLASSES),4)

    def test_known(self):
        self.assertFalse(search(1,2,0)["wins"])
        report = search(1,3,0)
        self.assertTrue(report["wins"])
        self.assertEqual(report["replays"],4*2*8)

    def test_blind_pair(self):
        for schedule in product(range(3),repeat=5):
            self.assertTrue(ambiguous(ISOLATED,CROSS,schedule,1,2))

    def test_larger_family(self):
        # The second gate replaces A by B. Outputs at B agree on every input.
        pair = (ISOLATED,(0,3,0,3))
        self.assertTrue(same_right(*pair))
        self.assertTrue(impossible(*pair,1,2,6))

    def test_no_belief_reads_the_plant(self):
        for d in (1,2):
            for line,x,b,j in product(range(1<<d),range(3),range(2),range(4)):
                out,new = step(CLASSES[j],x,d,line,b)
                self.assertIn((j,d,new),branches(((j,d,line),),d,x)[out])
