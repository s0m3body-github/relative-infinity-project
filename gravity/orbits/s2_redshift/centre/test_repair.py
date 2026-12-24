import unittest
import numpy as np
from .. import joint, fit
from . import repair as r


class Repair(unittest.TestCase):
    def test_primary_unchanged(self):
        a = joint.configuration("frame-3")
        expected = joint.observed(a).copy()
        out = []
        for method in r.METHODS:
            par, c = r.estimate(a, 1, fit.START, method)
            out.append(joint.project(a, par, c, 1))
            self.assertTrue(np.all(joint.observed(a) == expected))
        self.assertLess(float(np.max(np.ptp(out, axis=0))), 0.1)

    def test_guard(self):
        with self.assertRaises(ValueError):
            r.assess([])
        with self.assertRaises(ValueError):
            r.assess([({"method": "central", "block": 0}, {})] * 48)
