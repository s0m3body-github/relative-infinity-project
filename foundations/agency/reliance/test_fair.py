from fractions import Fraction as F
import unittest

from .fair import boundary, interior, static
from .plans import Planner


class Fair(unittest.TestCase):
    def test_constant(self):
        for keep in (False,True):
            plan = Planner(0,keep)
            for h in range(1,16):
                self.assertEqual(static(h,keep),plan.value(h,3*h))

    def test_switch(self):
        self.assertEqual(static(11,True),F(7,8)**11)
        self.assertGreater(static(12,False),F(7,8)**12)
        for h in (12,13,16):
            self.assertEqual(static(h,True)-static(h,False),
                             F(245*(h-11),32768)*F(7,64)**(h-2))

    def test_half(self):
        self.assertEqual(interior(2,0)[0],F(49,64))
        self.assertEqual(boundary(11,True,6),None)
