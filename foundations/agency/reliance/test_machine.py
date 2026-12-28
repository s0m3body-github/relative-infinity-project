from fractions import Fraction as F
import unittest

from .machine import compile_rack, play
from .plans import Planner


class Circuit(unittest.TestCase):
    def test_idle(self):
        plan = Planner(F(1,2),True)
        rows = compile_rack(plan,12)
        z = play(rows,F(1,2))
        self.assertEqual(z["live"],F(7,8)**12)
        self.assertEqual(z["fuel"],0)

    def test_compile(self):
        for keep in (False,True):
            for w in (0,F(1,128),F(1,64)):
                plan = Planner(w,keep)
                rows = compile_rack(plan,15)
                real = play(rows,w)
                self.assertEqual(real["live"],plan.value(15,45))
                self.assertEqual(real,play(rows,w,preset=True))
                self.assertEqual(real["live"],play(rows,w,flip=True)["live"])
                self.assertLessEqual(real["fuel"],45)
                if not keep:
                    self.assertTrue(all(m==j for row in rows for _,_,m,j in row))

    def test_matched(self):
        w = F(0)
        rows = compile_rack(Planner(w,True),12)
        z = play(rows,w)
        replay = play(rows,w,matched=z["law"])
        self.assertLess(replay["upper"],z["live"])
        self.assertLess(replay["upper"]-replay["live"],F(1,1<<140))
