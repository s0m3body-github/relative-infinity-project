"""Independent stationary curvature and finer gradient controls."""
import unittest
from . import speed_review as r


class Review(unittest.TestCase):
    def test_composition(self):
        x = r.curvature(r.p.Grid(384,112),r.p.BASE,r.m.INFERRED)
        self.assertGreater(x["curvature"],0.)
        self.assertLess(x["error"],2.e-10)
        self.assertLess(abs(x["tangent"]),1.e-10)

    def test_exchange(self):
        g = r.p.Grid(384,112)
        x = r.curvature(g,(.7,.7),.2)
        self.assertAlmostEqual(x["C"],0.,delta=1.e-11)
        self.assertLess(x["error"],2.e-10)

    def test_initial_clock_ratio(self):
        g = r.p.Grid(48,80)
        u = g.solve(r.p.BASE,0.,offset=-.1)
        self.assertAlmostEqual(u.w[1]/u.w[0],r.np.cos(.85)/r.np.cos(.6),delta=1.e-7)

    def test_even_velocity_series(self):
        series = [2+v*v+3*v**4-4*v**6 for v in (.02,.01,.005,.0025)]
        self.assertAlmostEqual(r.richardson(series)[-1],2.,delta=1.e-13)
