import math
import unittest
from . import delivery as d


class Events(unittest.TestCase):
    def test_spacelike(self):
        for v in (.8,1.6):
            self.assertLess(d.boost(10,16,v)[0],d.boost(10,0,v)[0])
            self.assertGreater(d.boost(10,16,-v)[0],d.boost(10,0,-v)[0])

    def test_scalar_gate(self):
        for speed in d.FRAMES:
            for nominal in (0.,1.):
                out = d.gate(speed,nominal)
                self.assertAlmostEqual(out[0],.5*nominal)
                self.assertAlmostEqual(out[1],1/3)
                self.assertLess(out[2],1.e-10)

    def test_collector(self):
        for k in (0,3,7,318,352):
            for layout in d.c.MODES:
                self.assertFalse(d.trial(layout,k,1)["flags"])
