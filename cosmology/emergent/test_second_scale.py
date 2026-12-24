"""Two-field signs and potential charge. Check against the original isolated wave."""
import unittest
from . import second_scale as q


class Second(unittest.TestCase):
    def test_isolated(self):
        for power in (0,2):
            p = q.model("X",32,0.,power)
            z = q.profile(p)
            a = q.read(p,z)
            self.assertLess(abs(a["virial"]),1.e-7)
            self.assertLess(abs(a["M"]-a["E"]),1.e-7)
            self.assertGreater(a["U"],.01)
            self.assertAlmostEqual(a["scale"],1. if power else a["matter"]/a["E"],delta=1.e-7)

    def test_reciprocal(self):
        p = q.model("Y",64,.001,2)
        a = q.read(p,q.profile(p))
        self.assertAlmostEqual(a["tail"],a["charge"],delta=3.e-7)
        self.assertAlmostEqual(a["Q"],4*p.angle,delta=2.e-8)
        self.assertGreater(a["Ub"],0.)
        self.assertLess(abs(a["virial"]),1.e-7)

    def test_screening(self):
        v = q.trial("X_128_weak_full_fine")
        self.assertLess(abs(v["R"]-1.),.002)
        self.assertLess(abs(v["R"]-v["prediction"][1]),.0008)
