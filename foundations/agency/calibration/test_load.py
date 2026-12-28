from fractions import Fraction as F
import unittest

from .policy import Plan, TEST, mix
from .forward import operate


class Spare(unittest.TestCase):
    def test_strict(self):
        for mode,limit in (("hit",F(6,7)),("full",F(6,7)),("life",F(48,49))):
            plan = Plan(True,mode)
            self.assertEqual(plan.score(2,limit,1),F(49,64))
            self.assertGreater(plan.score(2,limit+F(1,1000),1),F(49,64))

    def test_no_feedback(self):
        for p in (F(0),F(1,2),F(1)):
            for h in (2,7,14):
                self.assertEqual(Plan(True,"mute").score(h,p,1),Plan().score(h,p))

    def test_mortality(self):
        p = F(1)
        plan = Plan()
        table = plan.compile(2,p,1)
        self.assertEqual(table[0][0][0],TEST)
        z = operate(table,True)
        self.assertEqual(z["used"],(1,1,1))
        self.assertEqual(mix(z["score"],p),plan.score(2,p,1))
