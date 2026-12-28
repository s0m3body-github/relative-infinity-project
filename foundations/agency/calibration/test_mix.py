from fractions import Fraction as F
import unittest

from .policy import DEN, WAIT, Plan, ACT, TEST, kernel, mix, threshold
from .forward import contacts, operate
from ..reliance.fair import static


class Persistence(unittest.TestCase):
    def test_channels(self):
        for kind in (WAIT,ACT,TEST):
            for sense in (0,1):
                for keep in (False,True):
                    for mode in ("full","hit","life","mute"):
                        for tape in (False,True):
                            self.assertEqual(kernel(kind,sense,keep,mode),
                                             contacts(kind,sense,keep,mode,tape))

    def test_prior(self):
        for keep in (True,False):
            plan = Plan(keep)
            for h in (1,11,12,16):
                self.assertEqual(plan.score(h,F(1)),static(h,keep))
                self.assertEqual(plan.score(h,F(0)),F(7,8)**h)
            self.assertIsNone(threshold(11,keep)[0])
            self.assertTrue(0<threshold(12,keep)[0]<1)

    def test_execute(self):
        for keep in (False,True):
            for p in (F(0),F(1,2),F(1)):
                plan = Plan(keep)
                z = plan.compile(16,p)
                values = operate(z,keep)
                self.assertEqual(values["score"],plan.vector(16,p))
                self.assertEqual(mix(values["score"],p),plan.score(16,p))
                self.assertEqual(values,operate(z,keep,preset=True))
                self.assertEqual(sum(r[1][0] for r in kernel(WAIT,0,keep,"full")),DEN*7//8)
