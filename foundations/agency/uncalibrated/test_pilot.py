from fractions import Fraction as F
import unittest

from .channel import PAIR, R, law, contrast, decision
from .pilot import sample, trial, stream


class Pilot(unittest.TestCase):
    def test_middle_read(self):
        for r in (F(1),R):
            self.assertEqual(trial(1,r)["ends"],r**2/25)
            self.assertEqual(trial(1,r)["triple"],r**3/25)
        self.assertGreater(trial(2,F(1))["triple"],trial(2,F(1))["ends"])
        self.assertEqual(trial(1,F(1))["gain"],F(1,32000))
        self.assertEqual(trial(1,F(1))["best"],F(1,16000))

    def test_forecast(self):
        for v in (*PAIR,law(0,0),law(1,1),law(F(1,2),F(4,5))):
            a,b,z = sample(v,"score")
            self.assertEqual(a+b+z,1)
            self.assertEqual((2*a-5*b)/(16*(1+contrast(v))),decision(v)["delta"])

    def test_repairing(self):
        self.assertEqual(stream(2)["full"],0)
        self.assertEqual(stream(3)["full"],F(1,25))
        self.assertEqual(stream(4)["adjacent"],0)
        self.assertGreater(stream(4)["full"],0)
