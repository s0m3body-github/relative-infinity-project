import unittest
from fractions import Fraction as F

from . import planner as p


class First(unittest.TestCase):
    def test_single(self):
        for state,pair in zip(((3,3),(5,3),(7,3),(5,5)),(
                (F(1,2),F(45,256)), (F(5,8),F(23,32)),
                (F(5,8),F(61,64)), (1,F(63,64)))):
            self.assertEqual(p.Planner(3).pair(*state,1,(1,0)), pair)

    def test_selection(self):
        cell = p.Planner(3)
        self.assertEqual(cell.pair(8,4,2), (F(23,32),F(5909,8192)))
        self.assertEqual(max(cell.pair(8,4,2,(1,0))),F(3339,4096))
        self.assertEqual(p.Planner(3,years=True).pair(8,4,9),
                         (F(77186859514991,2**45),F(72607899377,2**35)))
        self.assertEqual(len(p.support())-2,9)

    def test_symmetry(self):
        cell = p.Planner(3)
        for t in ((4,5),(8,4),(2,8)):
            self.assertEqual(cell.pair(*t,3,(1,7)), cell.pair(*t,3,(7,1)))

    def test_partial_record(self):
        cell = p.Planner(3)
        for rr in (0,1):
            # A certain diagnostic hit followed by a command, energy returned.
            op = (rr,1,1,1-rr)
            self.assertEqual(cell.posterior(8,4,(1,1),op,6,2), (1,0))
            # A passive pulse detects nothing about K.
            self.assertEqual(cell.posterior(8,4,(1,1),(-1,0,0,-1),6,2), (1,1))
