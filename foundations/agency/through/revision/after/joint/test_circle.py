import unittest
from . import circle as c


class Circle(unittest.TestCase):
    def test_limit(self):
        for eta in (.71,.8,.8218036539333278,.89,.91):
            z=c.solve(eta)
            self.assertLess(z["v"],1)
            self.assertGreater(z["v"],.95)
            self.assertAlmostEqual(z["a2"]**2+z["o2"]**2,1.)
            self.assertLessEqual(z["v"],z["old"]+1e-10)
            self.assertAlmostEqual(z["bound"],z["v"]*z["ideal"])

    def test_inactive(self):
        self.assertIsNone(c.solve(.7))
        self.assertIsNone(c.solve(.915))

    def test_equal_axes(self):
        z=c.solve(.8)
        self.assertLess(c.test(.8,z["v"]-1e-6),0.)
        self.assertGreater(c.test(.8,z["v"]+1e-6),0.)
        self.assertGreaterEqual(z["one"],z["record"]-1e-10)
