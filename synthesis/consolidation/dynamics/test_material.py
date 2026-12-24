"""Two equilibrium equations, unchanged clocks and an independent radius screen."""
import unittest
from . import material as m
from . import shell


class Material(unittest.TestCase):
    def test_limit_and_matching(self):
        for x in (.3,.46,.58):
            eos = m.Material(.25,x,.75)
            h = eos.threshold
            e,p,c = eos.at(h)
            a,b,d = eos.at(h+1e-10)
            self.assertLess(abs(a/e-1),1e-7)
            self.assertLess(abs(b/p-1),1e-7)
            self.assertAlmostEqual(d,.75)
            for t in (h*.8,h*1.1):
                e,p,c = eos.at(t)
                r,l = eos.at(t+1e-7),eos.at(t-1e-7)
                self.assertAlmostEqual((r[1]-l[1])/(r[0]-l[0]),c,places=6)
                self.assertAlmostEqual((r[1]-l[1])/(2e-7*(e+p)),1.,places=6)

    def test_same_stars_and_both_branches(self):
        for strength in (1,4,16):
            for anchor in shell.anchors("rep"+str(strength),"0"):
                for axis in m.AXES:
                    star = m.star(m.Material(strength),anchor["depth"],axis)
                    self.assertLess(abs(star["mass"]/anchor["mass"]-1),2e-6)
                    self.assertLess(abs(star["km"]*1000/anchor["radius_m"]-1),2e-6)

    def test_core_and_conventional_reference(self):
        for k in (0.,.5,1.):
            for slope in (1/3,1):
                gas = m.Material(k,.40,slope)
                a,b = [m.star(gas,.42,axis) for axis in m.AXES]
                self.assertLess(abs(a["mass"]/b["mass"]-1),2e-6)
                self.assertLess(abs(a["km"]/b["km"]-1),2e-6)

    def test_spin_formula_and_error_direction(self):
        # Konstantinou & Morsink, Table 2, rows rounded to three decimal places.
        s = m.rotate(dict(mass=1.4,km=11.),400.)
        self.assertAlmostEqual(s["kepler"],1295.,delta=3.)
        self.assertAlmostEqual(s["km"]/11.-1,.017,delta=.002)
        self.assertAlmostEqual(s["mass"]/1.4-1,.015,delta=.002)
        self.assertLess(m.distance(11.5,[11.82,15.14]),0.)
        self.assertGreater(m.distance(13.,[10.73,12.31]),0.)
        self.assertEqual(m.distance(12.,[10.73,12.31]),0.)
