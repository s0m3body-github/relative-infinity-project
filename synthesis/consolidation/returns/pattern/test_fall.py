"""The independently imposed potential tests weight, inertia and phase separately."""
import unittest
from . import fall as f


class Fall(unittest.TestCase):
    def test_inertia_laser_and_isotope(self):
        for d in (0.,1/3,1.):
            a = .60
            pred = f.transfer(a,d,"mix")
            self.assertAlmostEqual(pred["Rb87"]["angle"],a)
            self.assertLess(pred["Li"]["angle"],pred["Rb85"]["angle"])
            self.assertEqual(pred["fall"]["inside"],d==0)
            self.assertEqual(pred["clocks"]["fast"]["inside"],d==0)
            self.assertTrue(pred["fall"]["reference"]["inside"])
            self.assertTrue(pred["clocks"]["slow"]["reference"]["pass"])
        self.assertFalse(f.transfer(.60,0.,"both")["fall"]["inside"])

    def test_uniform(self):
        for response in ("mix","both"):
            r = f.run("third","0.60",response,"up","32",duration=8)
            self.assertLess(abs(r["rate"]-r["expected"]),.001)
            self.assertAlmostEqual(r["initial"]["Q"],2.4,places=7)
            self.assertLess(abs(r["initial"]["X"]),1.e-7)
            self.assertLess(abs(r["force_error"]),1.e-8)

    def test_force(self):
        for d in ("0","third","1"):
            r = f.run(d,"0.60","mix","plus","32",duration=12)
            self.assertLess(r["end"]["P"],0.)
            self.assertLess(r["end"]["X"],0.)
            self.assertLess(abs(r["force_error"]),.0001)
            if d=="0":
                self.assertLess(abs(r["accel"]-1.),.005)
