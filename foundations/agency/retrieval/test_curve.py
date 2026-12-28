from fractions import Fraction as F
import unittest

from .curve_study import certify, route
from .line import optimize


class Corners(unittest.TestCase):
    def test_endpoints(self):
        for z in (F(0),F(1)):
            for experiment,strict in (("now",False),("one",True),("loss",False),("two",False)):
                path = route(experiment)
                gain = optimize(z,path)["score"]-optimize(z,path,"skip")["score"]
                self.assertEqual(gain>0,strict)

    def test_envelopes(self):
        for name in ("now","one"):
            case = certify(name,0)
            self.assertEqual(case["flags"],[])
            for j in range(13):
                z = F(j,96)
                for mode in ("optional","skip"):
                    value = max(a+b*z for l,r,a,b in case[mode] if l<=z<=r)
                    self.assertEqual(value,optimize(z,route(name),mode)["score"])
