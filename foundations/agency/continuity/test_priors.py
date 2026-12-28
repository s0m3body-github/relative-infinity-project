from fractions import Fraction as F
import unittest

from . import priors as p


class Priors(unittest.TestCase):
    def test_strict(self):
        for weight,start in ((F(0),96),(F(1),6)):
            experiment = p.Paths(128,weight)
            self.assertEqual(experiment.first(),start)
            self.assertEqual(experiment.gain(start-1, F(0)),0)
        self.assertEqual(p.Paths(96,F(0)).gain(96,F(0)),F(1,2**105))

    def test_charge(self):
        law = p.Paths(96,F(0))
        self.assertGreater(law.gain(96,F(1,2**110)),0)
        self.assertEqual(law.gain(96,F(1,2**105)),0)

    def test_opposite(self):
        for n in (1,6,96):
            outcome = p.matched(n)
            self.assertFalse(outcome["flags"])
            self.assertLess(outcome["low"],0)
            self.assertGreater(outcome["high"],0)
