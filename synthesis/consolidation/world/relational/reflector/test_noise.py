"""Frozen source and equilibrium checks for the separate sensitivity calculation."""
from math import exp, pi
import unittest

from simulator import hoi
from .noise import cascade


class Filter(unittest.TestCase):
    def test_equilibrium(self):
        for occupation in (.003, .13):
            for transmit in (False, True):
                result = cascade(0., transmit, occupation, True)
                self.assertAlmostEqual(result["intensity"], occupation*55/164, delta=1.e-9)
                self.assertAlmostEqual(result["zero"], 2., delta=1.e-9)
                self.assertAlmostEqual(result["side"], 1+exp(-2*pi*55*.01), delta=1.e-9)

    def test_primary(self):
        for n,t in ((.8,True), (.4,False)):
            for occupation in (0., .007):
                for shared in (False, True) if not occupation else (False,):
                    result = cascade(n,t,occupation,shared)
                    original = hoi.correlator(n,t,thermal=occupation)
                    for key in ("intensity","jitter","side"):
                        self.assertAlmostEqual(result[key],original[key],delta=1.e-9)
