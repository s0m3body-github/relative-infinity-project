"""Frozen angle, spatial crossing and direction checks."""
import unittest
from . import clock_directions as d


class Directions(unittest.TestCase):
    def test_given_crossing(self):
        x,y = [d.m.form(a,d.KSTAR) for a in d.m.p.BASE]
        self.assertAlmostEqual(x,1.232110537,delta=2.e-9)
        self.assertAlmostEqual(x,y,delta=1.e-10)
        self.assertLess(d.static_gap(.5),0.)
        self.assertGreater(d.static_gap(.6),0.)

    def test_spatial_fourth(self):
        self.assertAlmostEqual(d.J(d.m.MATCH)-d.J(.6),2.7604187805,delta=2.e-9)

    def test_null_and_order(self):
        r = d.ray("matched",192,128,.04)
        self.assertLess(abs(r["null"]["delta"]),1.e-11)
        self.assertGreater(r["target"]["c6"]**2,1.e-12)
        self.assertLess(abs(r["target"]["c4"]),1.e-7)
        self.assertLess(abs(r["target"]["delta"]),abs(r["static"]["delta"]))

    def test_series(self):
        for case in ("base","matched"):
            row = d.ray(case,192,128,.01)
            for tag in d.RAYS:
                self.assertLess(abs(row[tag]["series"]-row[tag]["delta"]),2.e-11)
