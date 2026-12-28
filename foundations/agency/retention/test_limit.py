from fractions import Fraction as F
import unittest

from .limit_study import effective, pieces
from .loan import optimize


class Limit(unittest.TestCase):
    def test_atom(self):
        for t in range(1,13):
            r = F(7,8)**t
            one = t*F(1,8)*F(7,8)**(t-1)
            self.assertEqual(effective(t),one/(2*(r+one)))
        self.assertGreater(effective(4),F(41,226))
        self.assertLess(effective(3),F(41,226))

    def test_switch(self):
        base = optimize(F(0),kind="reserve")["score"]
        self.assertEqual(optimize(F(0),F(41,226))["score"],base)
        self.assertGreater(optimize(F(0),F(41,226)-F(1,100000))["score"],base)

    def test_missed_corner(self):
        for z in (F(15,12614),F(12599,12614)):
            base = optimize(z,kind="reserve")["score"]
            self.assertEqual(base,F(49040695,62521344))
            self.assertGreater(optimize(z,F(41,226))["score"],base)
            self.assertGreater(optimize(z,effective(4))["score"],base)

    def test_envelope_and_ties(self):
        # The first line only touches at one endpoint.
        lines = [(F(2),F(-4)),(F(1),F(1)),(F(2),F(-2)),(F(0),F(5))]
        def pick(z):
            return max(lines,key=lambda line:line[0]+line[1]*z)
        result = pieces(F(0),F(1),pick)
        self.assertEqual([(lo,hi) for lo,hi,_ in result],[(0,F(2,7)),(F(2,7),1)])
