"""Loss of an orbital modulation must survive a physically rotating readout."""
import unittest
from . import eccentric as e


class Eccentric(unittest.TestCase):
    def test_constant_and_modulated_signals(self):
        for lag in (.125,.25,.49):
            circle = e.integrate(0.,lag,0.,4096)
            self.assertAlmostEqual(circle["tidal"],1,places=13)
            self.assertAlmostEqual(circle["fixed"],e.np.cos(2*e.np.pi*lag)**2,places=13)
            orbit = e.integrate(.61,lag,0.,4096)
            self.assertLess(orbit["tidal"],.99)
            self.assertAlmostEqual(orbit["tidal"],orbit["late"],places=12)
            self.assertAlmostEqual(orbit["tidal"],e.integrate(.61,-lag,0.,4096)["tidal"],places=12)

    def test_signed_clock_and_domain(self):
        for name in e.NAMES:
            for kind in e.KINDS:
                old = e.entry(name,kind)
                inputs = e.settings(name,old)
                point = e.integrate(inputs[0],inputs[2],0.,8192)
                self.assertAlmostEqual(point["fixed"],old["power"],places=9)
                self.assertEqual(old["status"],"PASS" if kind=="crossing" else "GAP")
                self.assertEqual(old["standard"]["status"],"PASS")
                for b in (e.F(1,2),e.F(1,4)):
                    bounds = e.envelope(inputs,b)
                    y = 1-4*float(b*(1-b))*(1-point["tidal"])
                    self.assertLessEqual(float(bounds.low),y)
                    self.assertGreaterEqual(float(bounds.high),y)
