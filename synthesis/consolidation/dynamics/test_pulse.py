"""Freeze signs, causal clock, resolution and reversal checks before launching pulses."""
import unittest
from . import pulse


class LocalPulse(unittest.TestCase):
    def test_constant_change_of_time_label(self):
        for direction in ("out","in"):
            self.assertLess(pulse.gauge(direction),1.e-10)

    def test_neighbour_flux_and_reverse(self):
        for direction in ("out","in"):
            r = pulse.measure("rep4",0,"boost",direction,"single",200,.65)
            self.assertLess(r["energy_drift"],2e-8,r["energy_drift"])
            self.assertLess(r["cut_residual"],2e-8)
            self.assertLess(r["momentum_residual"],2e-8)
            self.assertLess(r["reverse"],2e-7)
            self.assertGreater(r["partial"],.01)
            self.assertGreater(r["transfer"],.02)
            self.assertLess(r["early"],.01)
            self.assertGreater(r["observed_peak"],1e-5)

    def test_signed_observation_and_two_refinements(self):
        a,b,c = [pulse.measure("rep1",0,"boost","out","single",n,courant)
                 for n,courant in ((200,.65),(200,.325),(400,.65))]
        self.assertLess(pulse.diff(a,b),.15)
        self.assertLess(pulse.diff(a,c),.45)
        self.assertGreater(pulse.diff(c,pulse.measure("rep1",0,"bare","out","single",400,.65)),.05)
