"""What the shared work must preserve before looking at intermediate couplings."""
from fractions import Fraction
import unittest
from . import balance as b


class Balance(unittest.TestCase):
    def test_uniform_weak_ball(self):
        # Cumulative charge r^3, D/s=(3-r^2)/4, P/(s e)=(1-r^2)/2.
        coefficient = sum(Fraction(3*a,16*(3+2*j)) for j,a in enumerate((9,-18,5)))
        self.assertEqual(coefficient,Fraction(3,140))
        self.assertEqual(b.defect(0,-coefficient,1),coefficient)
        self.assertEqual(b.defect(1,-coefficient,1),0)
        self.assertGreater(b.defect(-1,-coefficient,1),0)

    def test_recover_two_old_solvers(self):
        for k,law in ((0,"once1"),(1,"tov")):
            for gas in ("rep4","helium"):
                r = b.fit(k,gas,"0","fine")[0]
                self.assertTrue(r["resolved"],r)
                self.assertLess(r["control_error"],2e-7)
                self.assertAlmostEqual(r["clock_charge"],1.,delta=3.e-9)
                self.assertLess(abs(r["moment_error"]),5.e-9)
                self.assertLess(abs(r["virial_error"]),5.e-9)
                if gas=="helium":
                    self.assertTrue(25<r["logg_z"]<26)
                elif k==1:
                    self.assertAlmostEqual(r["inertia"],1.,delta=5.e-9)
                    self.assertGreater(abs(r["mean_center"]-1.),1.e-5)
                else:
                    self.assertAlmostEqual(r["inertia"],1.00019401624,delta=2.e-8)
                    self.assertAlmostEqual(r["mean_center"],1.,delta=2.e-12)

    def test_timing_and_counterfactual(self):
        for k in (-1,0,.99,1.,1.01):
            stars = [b.fit(k,gas,"0","fine")[0] for gas in ("rep4","helium")]
            self.assertTrue(all(r["resolved"] for r in stars))
            ppm = b.fall(*stars)
            if k<1:
                self.assertLess(ppm,0.)
            elif k==1:
                self.assertAlmostEqual(ppm,0.,delta=.005)
            else:
                self.assertGreater(ppm,0.)
            if k==0:
                self.assertAlmostEqual(ppm,-193.97859,delta=.005)

    def test_two_coordinates(self):
        for k in (-1,0,1,1.01):
            a,c = [b.fit(k,"rep8","1",method)[0] for method in b.METHODS]
            self.assertLess(abs(a["inertia"]-c["inertia"]),1.e-8)
            self.assertLess(abs(a["radius_m"]/c["radius_m"]-1.),1.e-6)
