"""Measurement controls for the additional microwave register."""
from math import isclose
import unittest

from . import hoi
from .evidence import evaluate
from .lab.providers import routes


class Microwave(unittest.TestCase):
    def test_hot_and_cold_moments(self):
        for n in (.4, .8):
            z = hoi.correlator(n, False)
            self.assertAlmostEqual(z["broadband"], 0.)
            self.assertGreater(z["jitter"], z["filtered"])
            self.assertAlmostEqual(z["population"], hoi.scattering(5120., hoi.FIRST, n)["population"])
            self.assertAlmostEqual(hoi.correlator(n, True)["population"], z["population"])
            self.assertGreater(hoi.correlator(n, False, thermal=.01)["population"], z["population"])

    def test_resonant_weak_and_strong_limits(self):
        for f0,g in ((1.,1.), (7100.,73.)):
            cold = (f0,g,0.)
            self.assertEqual(hoi.scattering(f0,cold,0.)["linear"], 0j)
            self.assertLess(abs(hoi.scattering(f0,cold,1.e9)["saturated"]-1), 1.e-7)
            for f in (f0, f0*1.1):
                z = hoi.scattering(f,cold,0.)
                self.assertAlmostEqual(abs(z["linear"])**2+abs(z["linear"]-1)**2, 1.)
                self.assertEqual(z["saturated"], z["weak"])

    def test_all_marker_inputs_and_no_target_recalibration(self):
        self.assertEqual(len(hoi.power_data()),41)
        for channel in ("phase","magnitude"):
            for dbm in hoi.POWERS:
                rows = hoi.spectral_data(channel, dbm)
                self.assertEqual(len(rows),201)
                self.assertTrue(isclose(rows[0][0],6900.,abs_tol=.2))
                self.assertTrue(isclose(rows[-1][0],7300.,abs_tol=.2))

    def test_extra_cases_and_preserved_scores(self):
        self.assertTrue(set(hoi.CASES).isdisjoint(routes("ideal")))
        for name in hoi.CASES:
            row, = evaluate(case=name)
            self.assertEqual(row["case"], name)
            self.assertEqual(row["registration"], "microwave supplement")
            if name in ("hoi-coherent-power", "hoi-photon-correlations"):
                self.assertEqual(row["status"], "GAP")
        corr, = evaluate(case="hoi-photon-correlations")
        self.assertEqual([z["observed"] for z in corr["comparison"]["points"]],[2.31,.51])
        self.assertEqual([z["hajduch"] for z in corr["comparison"]["points"]],[1.,1.])
