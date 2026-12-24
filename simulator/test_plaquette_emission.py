"""Published emission controls and finite angular bounds for the same vacuum."""

import unittest
from copy import deepcopy
from fractions import Fraction as F
from math import cos, exp, pi, prod, sin, sqrt
from unittest.mock import patch

from quantum.electron_current.radiation import plaquette
from simulator import parity
from simulator.evidence import evaluate


class PlaquetteEmission(unittest.TestCase):
    def test_continuum_and_independent_angular_integral(self):
        self.assertTrue(plaquette.electric_weight(F(0)).contains(1))
        for t in (F(1, 16), F(1, 8)):
            electric, magnetic = 0.0, 0.0
            for i in range(160):
                z = (i + 0.5) / 160
                for j in range(80):
                    phi = (j + 0.5)*pi/160
                    u = [(1-z*z)*cos(phi)**2, (1-z*z)*sin(phi)**2, z*z]
                    a = [1-float(t)*x for x in u]
                    norm = 2*sqrt(prod(a))
                    electric += sum((1-x)*v for x, v in zip(u, a))/norm
                    magnetic += sum((1-x)*prod(a)/v for x, v in zip(u, a))/norm
            for weight, total in ((plaquette.electric_weight(t), electric),
                                  (plaquette.magnetic_weight(t), magnetic)):
                self.assertLess(float(weight.low), total/(160*80))
                self.assertLess(total/(160*80), float(weight.high))
        for bad in (-1, 1):
            with self.assertRaises(ValueError):
                plaquette.electric_weight(F(bad))

    def test_charge_recoil_and_refinement(self):
        for z in (1, 2):
            state = plaquette.dipole(z)
            r, mass_ratio = state.photon_fraction, state.gap_over_rest_energy
            self.assertTrue((r + mass_ratio*r*r/2).contains(1))
            self.assertLess(state.shell_t.high, F(2, 10**9))
            self.assertLess(state.lifetime_ns.high / state.lifetime_ns.low - 1, F(1, 10**8))
            finer = plaquette.dipole(z, F(1, 8))
            self.assertLessEqual(state.lifetime_ns.low, finer.lifetime_ns.low)
            self.assertGreaterEqual(state.lifetime_ns.high, finer.lifetime_ns.high)

    def test_hydrogen_and_helium_share_the_same_absolute_law(self):
        for original, successor in (("hydrogen-extra-width", "hydrogen-plaquette-lifetime"),
                                    ("helium-ion-extra-width", "helium-plaquette-lifetime")):
            old, = evaluate(case=original)
            new, = evaluate(case=successor)
            self.assertTrue(parity.same_measurement(old, new))
            self.assertEqual((old["status"], new["status"], new["standard"]["status"]), ("GAP", "PASS", "PASS"))
            for p in new["comparison"]["points"]:
                lo, hi = p["refinement_bounds_ns"]
                self.assertLessEqual(max(abs(v-p["observed"]) for v in (lo, hi)), 2*p["observed_se"])
        self.assertAlmostEqual(float(plaquette.dipole(2).lifetime_ns.low)*1000, 99.7, delta=0.03)

    def test_every_beam_scan_survives_the_transfer_with_its_original_score(self):
        old, = evaluate(case="hydrogen-beam-survival")
        new, = evaluate(case="hydrogen-plaquette-beam")
        self.assertTrue(parity.same_measurement(old, new))
        self.assertEqual((new["status"], new["standard"]["status"]), ("GAP", "GAP"))
        controls = new["beam_controls"]
        self.assertEqual([(r["run"], r["set"]) for r in controls if not r["plaquette_inside"]], [("T22", "6B")])
        self.assertTrue(all(r["plaquette_inside_at_setting"] for r in controls))
        for p, r in zip(new["comparison"]["points"], controls, strict=True):
            self.assertEqual(p["setting"], r["run"] + " " + r["set"])
            self.assertAlmostEqual(exp(p["hajduch"]), exp(r["plaquette_log"]), places=14)
            self.assertEqual(r["plaquette_inside"], r["reference_inside"])

    def test_credit_requires_both_original_speed_and_counting_controls(self):
        old, = evaluate(case="hydrogen-beam-survival")
        new, = evaluate(case="hydrogen-plaquette-beam")
        with patch.object(parity, "baseline", return_value=({}, {})):
            targets = parity.assess([old, new], "ideal")["targets"]
            original = [t for t in targets if t["case"] == old["case"]]
            self.assertEqual(sum(t["scope"] == "component" for t in original), 14)
            self.assertEqual(sum(t["scope"] == "calibration" for t in original), 15)
            self.assertTrue(all(t["status"] == "replayed" for t in original))
            for field in ("lower", "reference_log_at_setting"):
                altered = deepcopy(new)
                altered["beam_controls"][0][field] += 1e-4
                self.assertFalse(parity.same_measurement(old, altered))
                changed_old = deepcopy(old)
                changed_old["beam_controls"][0][field] += 1e-4
                revised = parity.assess([changed_old, altered], "ideal")
                self.assertTrue(all(t["status"] == "protocol changed" for t in revised["targets"]))
                del altered["beam_controls"][0][field]
                self.assertFalse(parity.same_measurement(old, altered))

    def test_positive_finite_time_updates_preserve_the_beam_decisions(self):
        from math import log, log1p

        report, = evaluate(case="hydrogen-plaquette-beam")
        for r in report["beam_controls"]:
            for suffix in ("", "_at_setting"):
                n = r["time_steps"+suffix]
                central = r["plaquette_log"+suffix]
                lo, hi = r["time_log_bounds"+suffix]
                self.assertGreater(n, 100)
                self.assertLessEqual(lo, central)
                self.assertLess(central, hi)
                self.assertLessEqual(-n*log1p(-central/n), hi + 1e-14)
                left, right = log(r["lower"]), log(r["upper"])
                if r["plaquette_inside"+suffix]:
                    self.assertLess(left, lo)
                    self.assertLess(hi, right)
                else:
                    self.assertGreater(lo, right)

    def test_all_eight_metastable_observations_on_the_same_vacuum(self):
        from quantum.electromagnetism.two_photon import magnetic

        for z, kind, measured, error in ((2, "rate_s", 525, 5), (8, "lifetime_ns", 453, 43),
                (9, "lifetime_ns", 237, 17), (16, "lifetime_ns", 7.3, .7), (18, "lifetime_ns", 3.487, .036),
                (28, "lifetime_ps", 217.1, 1.8), (36, "lifetime_ps", 36.8, 1.4),
                (36, "magnetic_fraction", .356, .015)):
            interval = plaquette.metastable(z, kind)
            lo, hi = magnetic.observable(z, kind)
            self.assertLessEqual(interval.low, lo)
            self.assertGreaterEqual(interval.high, hi)
            self.assertLess(max(abs(float(v)-measured) for v in (interval.low, interval.high)), 2*error)
