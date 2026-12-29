from fractions import Fraction as F
import unittest

from .late import check, moves


class Late(unittest.TestCase):
    def test_equal_and_unequal_costs(self):
        for r in (7,8):
            for j in (2,4,6):
                result = check(j,r,2,6)
                self.assertEqual(result["violations"],0)
                self.assertEqual(result["answer"],F(1,2)+F((j*r)**2,8192))
                self.assertGreater(result["kinks"],2)

    def test_silence(self):
        for r in (7,8):
            for h in (0,1,-1):
                state = (0,1,1) if not h else (1,1,1)
                self.assertEqual(sum(f for f,d,s in moves(4,r,state,h,0) if d==state),16*(8-r))
