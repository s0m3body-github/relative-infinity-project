"""An expansion background, a differential clock and an isotropic energy export."""
import math
import unittest
from . import rates as r


class Rates(unittest.TestCase):
    def test_scale(self):
        self.assertTrue(6.e-11 < r.hubble(67.19) < 7.e-11)
        self.assertTrue(7.e-11 < r.hubble(73.50) < 8.e-11)
        self.assertEqual(r.shift(14000.,0.),0.)
        # For a slow reduction of GM at fixed specific angular momentum,
        # the osculating circular radius grows inversely with GM.
        x = 1.e-5
        secant = ((1-x)**-2-(1+x)**-2)/(2*x)
        self.assertAlmostEqual(r.shift(r.YEAR,1.),secant,places=8)

    def test_orbit(self):
        for e in (0.,.1,.617,.85):
            for q in (-1.,-.55,0.,.5):
                d = r.average(e,q,1024)
                self.assertAlmostEqual(d["loss"],2.,places=12)
                self.assertAlmostEqual(d["tide"],0.,places=12)
                self.assertEqual(d["torque"],0.)

    def test_intervals(self):
        self.assertEqual(r.allowed(-5.,[-4.,-2.],2.),[.5,1.5])
        self.assertEqual(r.allowed(-5.,[-4.,-2.],-2.),[-1.5,-.5])
        self.assertIsNone(r.intersection([[1.,2.],[-1.,0.]]))
        self.assertEqual(r.intersection([[1.,2.],[2.,4.]]),[2.,2.])
        self.assertEqual(r.compare(3.,[1.,2.],[1.,3.])["residual"],[2.,1.])

    def test_timing(self):
        z = r.binary("j1012")
        a,b = z["rows"].values()
        self.assertEqual(a["scale"],b["scale"])
        self.assertEqual(a["standard"]["prediction"],b["standard"]["prediction"])
        self.assertNotEqual(a["band"],b["band"])
        self.assertEqual(r.binary("j0651")["scope"],"point-mass sensitivity")
