from fractions import Fraction as F
from unittest import TestCase
from .three import block, closed, machine, correspondence, run_boundary


class Third(TestCase):
    def test_registered(self):
        v = F(7,10)
        value = machine(v,1,16,3)
        self.assertEqual(value,closed(v,5,3))
        self.assertGreater(float(value),correspondence(v,1,16))
        self.assertGreater(value,F(14,17))

    def test_boundaries(self):
        for v in (F(0),F(1,2),F(1)):
            for k in (1,2,3):
                self.assertEqual(machine(v,1,12,k),closed(v,12//k,k))
                self.assertEqual(machine(v,1,12,k,-1),machine(v,1,12,k))
                self.assertEqual(machine(v,1,12,k),run_boundary(v,12,k))

    def test_only_three(self):
        self.assertEqual({block(s,z,i,3) for s in range(3) for z in (-1,1)
                          for i in range(1,5)},{0,1,2})
        for i in range(1,6):
            self.assertEqual(block(2,-1,i,3),2)
        self.assertEqual(machine(F(1,2),0,16,3),0)
