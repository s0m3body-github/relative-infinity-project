"""Sharp coupling limits and simultaneous count intervals."""
import unittest
import numpy as np
from itertools import permutations
from . import returning as r


class Histories(unittest.TestCase):
    def test_exact_discrete_transport(self):
        x = np.array([.1,.6,.8])
        g = np.array([1.,2.,3.])/6
        series = np.repeat(x,[1,2,3])
        v = r.moments(g,x)
        self.assertAlmostEqual(v["reverse"],min(series@p/6 for p in permutations(series)))
        self.assertAlmostEqual(v["same"],max(series@p/6 for p in permutations(series)))
        self.assertAlmostEqual(v["independent"],(g@x)**2)
        self.assertAlmostEqual(v["same"]-v["independent"],v["variance"])

    def test_no_freedom_for_uniform_transfer(self):
        a = r.moments(np.full(6,1/6),np.full(6,.9))
        self.assertAlmostEqual(a["reverse"],.81)
        self.assertAlmostEqual(a["same"],.81)
        self.assertEqual(r.allowed(.81,.81,.80,.82),[0.,1.])
        self.assertIsNone(r.allowed(.81,.81,.5,.75))

    def test_intersection(self):
        lo,hi = r.allowed(.3,.5,.35,.45)
        self.assertAlmostEqual(lo,.25)
        self.assertAlmostEqual(hi,.75)
        self.assertIsNone(r.intersect([[0.,.3],[.4,.8]]))
        self.assertIsNone(r.intersect([None,[.3,.5]]))
        self.assertEqual(r.intersect([[0.,.4],[.4,.8]]),[.4,.4])
