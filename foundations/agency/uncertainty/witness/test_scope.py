import unittest
from math import pi
from . import scope as s


class Access(unittest.TestCase):
    def test_endpoints(self):
        for t,goal in ((0.,0.),(pi/2,1.)):
            e = s.assess("pair",t,12)
            self.assertAlmostEqual(e["initial"][0],goal,places=5)
            self.assertAlmostEqual(e["late"][0],goal,places=5)
            self.assertAlmostEqual(e["bell"],1-.75*goal,places=7)

    def test_benchmark(self):
        e = s.assess("uniform",.2,12)
        self.assertAlmostEqual(e["bell"],.449038,places=6)
        self.assertGreaterEqual(e["final"][0]+1e-6,e["late"][0])
