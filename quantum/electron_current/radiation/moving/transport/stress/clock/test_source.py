"""Strong controls for a neutral approximation with the contact fixed."""
import unittest
from .neutral import catalogue, interaction, critical, margins
from .poles import obstruction


class SourceTest(unittest.TestCase):
    def test_massive_pair(self):
        z = obstruction()
        self.assertGreater(z["K0"], 2.35)
        self.assertLess(z["above"], 0)
        self.assertGreater(z["below"], 0)

    def test_neutral(self):
        c = catalogue(True)
        self.assertGreater(margins(c)["static"], .5)
        a, b = [interaction(c, k) for k in (.0001, .00005)]
        self.assertLess(abs(b[0, 3]/a[0, 3]-1), .0001)
        self.assertAlmostEqual(b[0, 3], b[3, 0], delta=1e-10)
        self.assertLess(b[0, 3], 0.)
        self.assertGreater(critical(c)["factor"], 1.)
