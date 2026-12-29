from fractions import Fraction as F
import unittest

from .freeze import frozen, published
from .latch import act, question, cycle


class Latch(unittest.TestCase):
    def test_cells(self):
        for k in ("1200","1400"):
            for (state,i,second,j),rule in frozen(k).items():
                self.assertEqual(act(state,(i==2)^(j==2)),rule)
                if second!="-":
                    self.assertEqual(question((2,4),i==2),second)

    def test_replay(self):
        for k in ("1200","1400"):
            for w in (0,1):
                c = cycle(k,w,"normal",True)
                original = published(k)["active"]["conditionally"][w]
                self.assertEqual(c[:3],tuple(map(F,original[:3])))
                self.assertEqual(c[2],F(39,64))
