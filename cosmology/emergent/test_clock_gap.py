"""References for outgoing and separated scalar perturbations."""
import unittest
from . import clock_gap as g


class Gap(unittest.TestCase):
    def test_previous_incident(self):
        y = g.open_case("base","weak",1,1.,144)
        self.assertAlmostEqual(y["full"],1.99861337e-6,delta=1.e-11)
        self.assertAlmostEqual(y["bare"],0.,delta=1.e-10)
        self.assertAlmostEqual(y["full"],y["bare"]+y["dressing"]+y["feedback"],delta=1.e-14)

    def test_gap_rescaling(self):
        z = g.open_case("base","none",4,.5,144)
        self.assertAlmostEqual(z["k"],g.m.on_shell(.5)[1]/4,places=14)
        self.assertLess(abs(z["dressing"])+abs(z["feedback"]),1.e-11)

    def test_separated_no_load(self):
        x = g.closed_case("base","none",96,1,160)
        self.assertLess(abs(x["together"]["full"]-x["apart"]["full"]),1.e-10)
        self.assertLess(abs(x["apart"]["feedback"]),1.e-12)

    def test_static_shared(self):
        z = g.closed_case("base","weak",192,0,208)["together"]
        old = g.m.p.Grid(384,160).solve(g.m.p.BASE,g.m.m.INFERRED)
        self.assertAlmostEqual(z["full"],old.contrast,delta=1.e-9)
