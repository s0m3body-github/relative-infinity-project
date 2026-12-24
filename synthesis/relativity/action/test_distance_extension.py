import unittest

import numpy as np
from . import distance_extension as ext, drift, distance_drift as old


class Extension(unittest.TestCase):
    def test_domain_and_seams(self):
        points = set(ext.AXIS)
        prior = set(old.AXIS)
        self.assertEqual(len(points),len(ext.AXIS))
        self.assertEqual(points & prior, {(x,v) for x in ext.SEAMS for v in (0,3,4)})
        full = {(i/20,v) for i in range(148,392) for v in (0,3,4)}
        self.assertEqual(full,points | {p for p in prior if not isinstance(p[0],str)})
        self.assertEqual(ext.windows([8.1,8.15,8.35,16.1,16.15]),[[8.1,8.15],[8.35,8.35],[16.1,16.15]])

    def test_scoring_and_empty_cell(self):
        z = np.zeros((4,13))
        co = np.zeros((4,64))
        flags = np.ones(4,dtype=bool)
        args = z,co,flags,flags,-1
        self.assertEqual(ext.score(*args)[:10],old.diagnostic(*args))
        self.assertEqual(ext.score(z,co,flags,~flags,-1),[0]*len(ext.ORDER))
        self.assertEqual(len(drift.LEVELS[4:11]),7)
        with self.assertRaises(ValueError):
            ext.reduce([])
