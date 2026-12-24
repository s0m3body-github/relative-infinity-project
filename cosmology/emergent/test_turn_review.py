"""Verify the Abel inverse without reusing the forward map."""
import unittest
from . import turn_review as q


class Reverse(unittest.TestCase):
    def test_constant(self):
        times = [(0.,0.),(.01,100.),(.02,200.),(.03,300.)]
        self.assertAlmostEqual(q.inverse(times,.015),22.25,10)
        self.assertIsNone(q.inverse(times,.032))

    def test_reversal(self):
        self.assertAlmostEqual(q.inverse([(0.,0.),(.02,0.)],.01),20.)
