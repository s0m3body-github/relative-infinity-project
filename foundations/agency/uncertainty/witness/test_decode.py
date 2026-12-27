import unittest
from . import decode as d


class Pair(unittest.TestCase):
    def test_return(self):
        trial = d.swaps("reverse-copy")
        self.assertEqual(trial["home"],.5)
        self.assertEqual(trial["copy_X"],1.)
        self.assertEqual(d.swaps("reverse")["home"],1.)

    def test_recover(self):
        r = d.swaps("clean")
        self.assertAlmostEqual(r["joint"],1.)
        self.assertAlmostEqual(r["home"],.25)
        self.assertAlmostEqual(r["early"],1.)
        self.assertAlmostEqual(r["late"],1.)

    def test_missing(self):
        r = d.swaps("classical")
        self.assertLessEqual(r["joint"],.25+1e-10)
