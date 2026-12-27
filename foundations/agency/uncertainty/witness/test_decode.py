import unittest
from . import decode as d


class Pair(unittest.TestCase):
    def test_recover(self):
        r = d.swaps("clean")
        self.assertAlmostEqual(r["joint"],1.)
        self.assertAlmostEqual(r["home"],.25)
        self.assertAlmostEqual(r["early"],1.)
        self.assertAlmostEqual(r["late"],1.)

    def test_missing(self):
        r = d.swaps("classical")
        self.assertLessEqual(r["joint"],.25+1e-10)
