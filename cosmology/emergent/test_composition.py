"""Only the second charge may be adjusted to match energy."""
import unittest
import numpy as np
from . import composition as m


class EqualEnergy(unittest.TestCase):
    def test_isolated_limit(self):
        g = m.p.Grid(128,112)
        target = g.solve(m.p.BASE,0.)
        x = m.match(g,.45,0.,target)
        self.assertAlmostEqual(np.sin(x["other"])+np.sin(.45),np.sin(m.p.BASE).sum(),places=11)
        self.assertLess(abs(x["delta"]),1.e-11)

    def test_exchange(self):
        g = m.p.Grid(384,160)
        target = g.solve(m.p.BASE,m.p.AT)
        row = m.match(g,.85,m.p.AT,target)
        self.assertAlmostEqual(row["other"],.6,places=11)
        self.assertLess(abs(row["delta"]),1.e-11)
        self.assertLess(abs(row["C"]+target.contrast),1.e-11)

    def test_tangent(self):
        g = m.p.Grid(128,112)
        target = g.solve(m.p.BASE,.5)
        slopes = [m.match(g,.60+k,.5,target)["delta"] for k in (.0001,-.0001)]
        self.assertAlmostEqual((slopes[0]-slopes[1])/.0008,-target.w[0]*target.contrast,delta=2.e-9)
