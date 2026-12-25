"""Check sector boundaries, the closed-error rule and the cosine enclosure."""
from fractions import Fraction as Q
import unittest
from . import alignment as a


class Geometry(unittest.TestCase):
    def test_precision(self):
        for d,c in [(0,1),(60,Q(1,2)),(90,0),(120,-Q(1,2)),(180,-1)]:
            low,high = a.enclose_cos(Q(d))
            self.assertLessEqual(low,c)
            self.assertGreaterEqual(high,c)
            self.assertLess(high-low,Q(1,10**15))

    def test_fold(self):
        self.assertEqual(a.arc(0,0), (0,0))
        self.assertEqual(a.arc(9,0),(Q(891,5),180))
        self.assertEqual(a.arc(17,4),(Q(103,5),Q(137,5)))

    def test_necessary_strict_margin(self):
        self.assertEqual(a.classify(.01, [(0.,0.),(.02,.02)]),[0,1])
        self.assertEqual(a.classify(0.,[(.1,.2)]),[])

    def test_threshold(self):
        self.assertTrue(a.score(4,True)["separable"])
        self.assertFalse(a.score(5,True)["separable"])
        self.assertFalse(a.score(0,False)["separable"])
