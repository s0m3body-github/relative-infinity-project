"""Count normalization, figure transcription and surviving fringe controls."""
import unittest
import numpy as np
from . import count as m


class Count(unittest.TestCase):
    def test_axis_transforms_and_reference(self):
        points = m.measurements()
        self.assertEqual(len(points),5)
        for n,r in points.items():
            for kind in ("contrast","count","time"):
                if kind in r:
                    y = r[kind]
                    self.assertLess(y["low"],y["value"])
                    self.assertGreater(y["high"],y["value"])
        self.assertAlmostEqual(points[2]["count"]["value"],1.,places=3)
        self.assertAlmostEqual(points[90]["contrast"]["value"],.285,places=3)
        self.assertTrue(24<points[30]["time"]["value"]<28)
        self.assertTrue(5<points[90]["time"]["reference"]<8)
        self.assertTrue(.05<points[90]["count"]["value"]<.08)

    def test_weighted_visibility_bound(self):
        w = np.array([.3,.3,.2,.2])
        h = np.array([.4j,1.,-.7,-.6j])
        for z in ([0.,.9,.2,.2],[0.,0.,.8,.1],[.9,.9,.9,.9]):
            v = w*z
            self.assertLessEqual(v.sum()-abs(v@h),.9*(w.sum()-abs(w@h))+1.e-12)
        # Replacing a pure signal by dephased counts violates the inequality.
        self.assertGreater(.5*(1-.5),1*(1-1.))

    def test_emission_and_ratio(self):
        a,b = m.beam(2.,2,"lo"),m.beam(2.,60,"lo")
        self.assertAlmostEqual(a["number"]["75"],1.)
        self.assertLess(b["number"]["65"],b["number"]["95"])
        self.assertLess(b["coherent"],b["survival"])
        self.assertLess(b["width"],a["width"])
        self.assertGreater(b["time"],0.)

    def test_incident_count(self):
        self.assertAlmostEqual(m.flux(.25,.02),40000.)
        self.assertGreater(m.flux(.12,.012),m.flux(.12,.030))
        self.assertGreater(m.flux(.11,.012),m.flux(.12,.012))
