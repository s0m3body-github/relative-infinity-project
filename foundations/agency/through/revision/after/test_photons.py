import unittest
from math import sqrt
from . import photons as p


class Data(unittest.TestCase):
    def test_bookkeeping(self):
        self.assertEqual(len(p.NUM),7)
        self.assertEqual(len(p.FIG),14)
        self.assertEqual([z["duplicate"] for z in p.FIG if z["duplicate"]],["H","F8","F96"])
        self.assertEqual(p.NUM[-1]["first"],"2.1056")

    def test_curves(self):
        self.assertAlmostEqual(p.ideal("Feng",.8)[0],sqrt(8)*.8)
        self.assertAlmostEqual(p.ideal("Feng",.96)[0],p.ideal("Feng",.96)[1])
        self.assertAlmostEqual(p.ideal("Feng",1)[1],2.)
        self.assertAlmostEqual(p.ideal("X12",0)[1],sqrt(8))
        self.assertAlmostEqual(p.ideal("X13",1)[1],2*p.sin(p.radians(71.57)))

    def test_weights(self):
        z=p.trial("2")
        self.assertAlmostEqual(z["primary"]["value"],2.18)
        self.assertAlmostEqual(z["primary"]["error_max"],.02)
        self.assertFalse(z["strong"]["above"])
        self.assertLess(p.trial("4")["primary"]["margin"],0)

    def test_axes(self):
        self.assertAlmostEqual(p.digit(p.FIG[0])["x"],2.,places=2)
        for i in [2,8,12]:
            self.assertTrue(p.digit(p.FIG[i])["duplicate_ok"])
