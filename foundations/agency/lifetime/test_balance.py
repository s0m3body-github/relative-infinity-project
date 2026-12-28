from fractions import Fraction as F
import unittest

from . import balance as b


class Balance(unittest.TestCase):
    def test_selective(self):
        for name,expected in (("bias",[F(15,16),F(1,16)]),("fair",[F(1,2)]*2),
                              ("report",[F(1,2)]*2)):
            rows = b.first(b.SPECIAL[name],"hit")
            self.assertEqual(list(b.rates(rows)),expected)

    def test_distinction(self):
        agent = b.Planner(6)
        hidden = b.score(agent,b.first(b.SPECIAL["fair"],"none"),0)
        conditional = b.score(agent,b.first(b.SPECIAL["fair"],"orientation"),0)
        bit = b.score(agent,b.first(b.SPECIAL["report"],"hit"),0)
        self.assertEqual(conditional,F(610529378640363,2**54))
        self.assertLess(hidden,agent.pair(3,8,8)[0])
        self.assertEqual(bit,agent.pair(3,8,8)[1])
