from fractions import Fraction as F
import unittest

from . import forward as fw
from .cell import branch
from .mark import RULES
from .planner import Planner


class Receipts(unittest.TestCase):
    def test_microstates(self):
        for op in set(op for rule in RULES for op in rule):
            for q in (0,12,14,16):
                for p,e,m in ((6,3,8),(3,8,4),(3,2,3),(6,6,6)):
                    for k in (0,1):
                        exact = {(x,y):w[k] for x,y,*w in branch(p,e,m,q,*op) if w[k]}
                        self.assertEqual(fw.visible(p,e,m,k,q,op),exact)

    def test_deadline(self):
        cell = Planner(6)
        for h in range(1,9):
            chosen = cell.pair(3,8,h)
            self.assertEqual(chosen[1]>chosen[0],h==8)
            self.assertEqual(fw.play(cell,(3,8),h,14)["end"],str(max(chosen)))
        self.assertEqual(chosen,(F(147693183921189,2**52),F(610566873228459,2**54)))

    def test_levels(self):
        for p in ((1,1),(8,1),(1,8),(0,1),(1,0)):
            self.assertEqual(fw.limit(p,5), p)
        self.assertEqual(fw.limit((1,512),5),(1,8))
        self.assertEqual(fw.limit((1,0),3),(8,1))
        self.assertEqual(fw.limit((1,8),1),(1,1))

    def test_saturated_first_read(self):
        cell = Planner(6)
        hit,miss = (1,1,1,0),(1,1,0,0)
        self.assertEqual(cell.posterior(8,8,(1,1),hit,4,5),(1,3))
        self.assertEqual(cell.posterior(8,8,(1,1),miss,4,5),(25,11))
        self.assertEqual(cell.posterior(8,7,(1,1),hit,4,5),(1,9))
        self.assertEqual(cell.posterior(8,7,(1,1),miss,4,5),(73,17))
        self.assertEqual(fw.limit((25,11),17),(1,1))
        self.assertEqual(fw.limit((73,17),17),(8,1))
        self.assertEqual(fw.limit((25,11),0),(25,11))

    def test_no_binding(self):
        cell = Planner(6,fresh=True)
        for h in range(1,6):
            score = fw.play(cell,(3,8),h,14,renew=True)
            self.assertEqual(score["end"],str(max(cell.pair(3,8,h))))
