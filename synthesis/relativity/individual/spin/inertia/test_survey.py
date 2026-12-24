"""Protect the distinction between an interval fit, robustness and central equality."""

import unittest
from . import survey as a


class Survey(unittest.TestCase):
    def test_outside_box_light_start_does_not_change_physical_cuts(self):
        state = a.r.b.geometry(616.9,500.,0.22,0.085,85.)
        self.assertGreater(state[0]+state[1],1.)
        record = a.readout(state,"shared")
        self.assertFalse(record["optical"])
        self.assertAlmostEqual(record["k1"],616.9,places=7)
        ordinary = a.lim.c.PAIR[0]
        old = a.r.enclose(ordinary,0,a.F(0))
        new = a.unrestricted(ordinary)
        for key in ("reference","k1"):
            self.assertTrue(old[key].overlaps(new[key]))

    def test_shared_has_less_restrictive_gate(self):
        params = dict(G=9., power=0.90, feedback=0.05, carbon=0.8, upper=0.06)
        self.assertGreater(min(a.gate("shared", params)), 0)
        self.assertLess(min(a.gate("all", params)), 0)
        params["power"] = 0.95
        self.assertGreater(min(a.gate("all", params)), 0)
        self.assertLess(min(a.gate("materials", params)), 0)

    def test_centre_questions_differ(self):
        params = dict(G=8.9, power=0.94, feedback=0.025)
        self.assertGreater(min(a.gate("prompt", params)), 0)
        self.assertLess(min(a.gate("delayed", params)), 0)
        params["G"] = 9.4
        self.assertLess(min(a.gate("prompt", params)), 0)
        self.assertGreater(min(a.gate("delayed", params)), 0)

    def test_numerical_against_outward_inputs(self):
        for state in a.lim.c.PAIR:
            quick = a.quantities(state)
            precision, _ = a.exact(state)
            for k, v in quick.items():
                self.assertAlmostEqual(float(precision[k].low), v, places=10)
                self.assertAlmostEqual(float(precision[k].high), v, places=10)
            self.assertLess(precision["carbon"].high, 1)
            self.assertTrue(0 < precision["feedback"].low < precision["upper"].low)

    def test_carbon_disc(self):
        self.assertTrue(0 < a.WEIGHTS.sum() < a.WEIGHTS.sum()*0.18/0.16 < 1)
        for t in (0.02, 0.14, 0.5):
            z = a.oscillator(t, a.PERIODS, a.WEIGHTS)
            for k in (0.16, 0.17, 0.18):
                factor = 0.18/k
                self.assertLessEqual(abs(z*(factor-1))+1-a.WEIGHTS.sum()*factor,
                                     1-a.WEIGHTS.sum()+1.e-14)
