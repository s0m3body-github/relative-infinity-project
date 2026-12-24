"""Prediction and control tests for a relaxing material that pays for expansion."""
import unittest
from . import balance as b


class Balance(unittest.TestCase):
    def test_scaling(self):
        for h in b.r.H.values():
            a = b.limit(h)
            self.assertTrue(.40<a["free"]["prediction"]<.50)
            self.assertTrue(a["free"]["inside"] and a["bound"]["inside"])
            self.assertGreater(a["one_year_TW"],b.MAX_HEAT)
            self.assertLess(a["one_day_TW"],1.)
            self.assertLess(a["rapid_solar_years"],1.e8)
            self.assertGreater(a["rapid_solar_years"],a["rapid_clock_years"])
            self.assertGreater(a["rapid_clock_years"],a["rapid_heat_years"])
            self.assertFalse(a["uncompensated_clock"]["inside"])

    def test_flows(self):
        # The same energy cannot both heat the planet and escape invisibly.
        self.assertEqual(b.fractions(0.,0.,1.),[0.,1.])
        self.assertEqual(b.fractions(2*b.CAP,2*b.MAX_HEAT,1.),[.5,.5])
        self.assertIsNone(b.fractions(4*b.CAP,2*b.MAX_HEAT,1.))
        self.assertEqual(b.fractions(4*b.CAP,2*b.MAX_HEAT,0.),[0.,1.])

    def test_capacity(self):
        self.assertEqual(b.power(0.),0.)
        self.assertAlmostEqual(b.power(2*b.CAP)/b.power(b.CAP),2.)
        self.assertLess(b.power(b.CAP,2),b.power(b.CAP))
        self.assertGreater(b.power(b.CAP,-2),b.power(b.CAP))
