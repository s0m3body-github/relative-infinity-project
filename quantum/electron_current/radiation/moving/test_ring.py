"""Known laboratory data and predeclared high-wave-number controls."""
from math import pi, sqrt
import unittest
from . import ring as r


class RingTest(unittest.TestCase):
    def test_scoring_uses_lab_measurement(self):
        for row in r.IONS:
            t,err = next(iter(row["theory"].values()))
            g = row["gamma"][0]
            standard = r.score(row,t,err,g,1.)
            self.assertAlmostEqual(standard["predicted"], t*g)
            self.assertTrue(standard["pass"])
            self.assertFalse(r.score(row,t,err,1.,0.)["pass"])
            self.assertLess(abs(r.spectroscopy(row)[0]/t-1),.05)

    def test_recoil_threshold(self):
        for row in r.IONS:
            g = row["gamma"][0]
            b = sqrt(1-g**-2)
            self.assertLess(b,7/(3*pi))
            self.assertGreater(b,2/pi)
            h = r.critical(b,380000)
            for s in (.99,1.,1.01):
                value = r.energy(pi, [1.,0.,0.], b, 380000, h*s, 0., 0.)[0]
                if s==1:
                    self.assertAlmostEqual(value,0.,delta=1.e-13)
                else:
                    self.assertGreater(value*(1-s),0.)

    def test_reversed_and_improved(self):
        for b in (.708,.710):
            for c,forward in ((0.,True),(1/6,False),(1/3,False)):
                for sign in (-1,1):
                    end = r.energy(pi, [1.,0.,0.], sign*b, 380000, 1., c, 0.)
                    self.assertEqual(end[0]<0,forward and sign>0)
                    self.assertGreater(end[2],0.)

    def test_low_frequency_reference(self):
        for row in r.IONS:
            g = row["gamma"][0]
            for i,rate in enumerate(r.low(g,380000,0.,1.,1/6,1,64)):
                self.assertAlmostEqual(rate, [1/g,g*(1+(1-g**-2)/3)][i],delta=1.e-10)
