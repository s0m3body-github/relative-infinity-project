from fractions import Fraction as F
import unittest

from . import loan
from .flight import execute, replay_check


class Recheck(unittest.TestCase):
    def test_return(self):
        for z in (F(0),F(1,2),F(1)):
            for mode in ("none","force","optional"):
                policy = loan.optimize(z,F(1,8),F(3,4),price=mode)
                self.assertEqual(replay_check(policy,z,F(1,8),F(3,4)),[])
                self.assertEqual(sorted(loan.permutation(policy)),list(range(12)))

    def test_selective(self):
        z,h = F(1,2),F(1)
        keep = loan.optimize(z)
        buy = loan.optimize(z,h=h,price="optional")
        self.assertGreaterEqual(buy["score"],keep["score"])
        self.assertEqual(loan.optimize(z,h=F(0),price="optional")["paid"],0)
        data = execute(buy,z,F(0),h)
        self.assertEqual(data["event"],F(9,1024))
        self.assertEqual(data["births"],buy["score"]*data["event"])
