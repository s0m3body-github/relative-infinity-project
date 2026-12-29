from fractions import Fraction as F
from unittest import TestCase
from .bit import ceiling, full, optimal, verify, exhaustive


class OneBit(TestCase):
    def test_exact(self):
        v = F(7,10)
        self.assertEqual(ceiling(v,1),F(14,17))
        for c in (0,1,-1):
            rows = optimal(v,c,5)
            self.assertEqual(rows[0][0],v)
            self.assertEqual(rows[1][0],v)
            self.assertEqual(full(v,c,2),[v,v])
            for best,word,_ in rows:
                self.assertEqual(verify(v,c,word),best)
                if c==0:
                    self.assertEqual(best,v)

    def test_adaptive(self):
        rows = optimal(F(1,2),1,3)
        self.assertEqual(rows[-1][0],F(19,32))
        self.assertEqual(full(F(1,2),1,3)[-1],F(11,16))
        self.assertEqual(exhaustive(F(1,2),1,3),F(19,32))

    def test_sign(self):
        v = F(1,3)
        self.assertEqual([x[0] for x in optimal(v,F(-4,5),6)],
                         [x[0] for x in optimal(v,F(4,5),6)])
        for c in (-1,0,1):
            self.assertEqual(optimal(F(0),c,5)[-1][0],0)
            self.assertEqual(optimal(F(1),c,5)[-1][0],1)
