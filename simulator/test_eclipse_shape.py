"""Transfer of the local stellar response to two previously missed eclipse observables."""

import unittest
from fractions import Fraction as F
from itertools import combinations
from copy import deepcopy

from gravity.compact_binary.strong_fall.moving_shell.stress.delay import hot_star, impedance, survey_record
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse import (
    clocks,
    spectra,
)
from simulator import parity


class EclipseShape(unittest.TestCase):
    def test_velocity_forecast_uses_both_stellar_moments_and_the_same_forward_clock(self):
        trial = clocks.secondary_velocity_test()
        a, b = trial["velocity_windows_kms"]["reference"]
        c, d = trial["velocity_windows_kms"]["candidate"]
        self.assertTrue(a < c < b < d)
        self.assertGreater(min(trial["minimum_log_rate_slope_per_kms"].values()), 0)
        linked = clocks.survey()["brown_mass_junction"]["linked_with_profile_inertia"]
        for key in ("rate", "reference"):
            self.assertAlmostEqual(trial["linked_forward"][key], linked[key], places=8)

    def test_return_power_bound_for_all_phases(self):
        for q in (F(333, 1000), F(395, 1000), F(481, 1000), F(1), F(3)):
            beta = impedance.delayed_share(1, q)
            lo, hi = clocks.passive_power(beta)
            self.assertEqual(lo, (1 - 2 * beta) ** 2)
            self.assertEqual(hi, 1)
            self.assertEqual(clocks.passive_power(impedance.delayed_share(q, 1)), (lo, hi))
            for i, j in [(0, 0), (1, 3), (3, 3), (4, 5)]:
                value = abs(impedance.amplitude(1, 1, float(q), i / 12, j / 12, float(beta))) ** 2
                self.assertLessEqual(float(lo) - 1e-14, value)
                self.assertLessEqual(value, 1 + 1e-14)
        self.assertEqual(clocks.passive_power(F(3, 4)), (0, 1))

    def test_one_return_uses_the_stellar_static_moment(self):
        plain = clocks.transfer(0.395, 0.139, 0.280, 0.5, "kelvin")
        self.assertAlmostEqual(plain["power"], hot_star.shape_power(0.395, 0.139, 0.280), places=11)
        for model in ("spectrum", "rms"):
            v = clocks.transfer(0.395, 0.139, 0.280, 0.25, model)
            self.assertGreaterEqual(v["power"], v["moment_floor"] - 1e-12)
            self.assertAlmostEqual(clocks.transfer(1 / 0.395, 0.280, 0.139, 0.25, model)["power"], v["power"])
        self.assertAlmostEqual(clocks.transfer(0.395, 0.139, 0.280, 0, "rms")["power"], 1.0)

    def test_one_return_has_a_finite_error_bound_on_the_clock(self):
        bound = clocks.gravity()["compression_bound"]
        trials = clocks.gravity()["central_comparisons"]
        change = abs(trials["junction_spectrum"]["log_g"] - trials["junction_rms"]["log_g"])
        self.assertTrue(change <= bound["log_g"] < 0.002)
        survey = clocks.survey()
        for label in ("nominal", "witness"):
            certificate = survey["compression_bounds"][label]
            self.assertLessEqual(certificate["absolute_change"], certificate["rate_bound"])
            self.assertLess(certificate["rate_bound"], 0.10)
        self.assertLess(clocks.gravity()["shape_box_compression_bound"]["log_g"], 0.0002)
        self.assertLess(survey["compression_bounds"]["original_box"]["rate_bound"], 0.065)
        brown_fast = (
            survey["brown_compressed_enclosure"][0] - survey["compression_bounds"]["brown_box"]["rate_bound"]
        )
        self.assertGreater(brown_fast, survey["metrics"]["observed_high"] + 0.88)

    def test_spectral_gravity_remains_inside_for_any_material_return_at_central_shape(self):
        old, new = hot_star.gravity_report(), clocks.gravity()
        self.assertEqual((old["status"], new["status"], new["standard"]["status"]), ("GAP", "PASS", "PASS"))
        self.assertEqual(new["criterion"], old["criterion"])
        self.assertEqual(new["standard"], old["standard"])
        self.assertEqual(new["shape"], old["shape"])
        self.assertTrue(parity.same_measurement(old, new))
        lo, hi = new["central_all_returns_log_g"]
        self.assertGreater(lo, 7.63)
        self.assertLess(hi, 7.87)
        self.assertLess(new["metrics"]["forecast_low"], lo)
        self.assertGreater(new["metrics"]["forecast_high"], hi)

    def test_survey_replay_keeps_one_quarter_and_the_original_clock(self):
        old, new = survey_record.report(), clocks.survey()
        self.assertEqual(new["frozen_delayed_fraction"], 0.25)
        for key in (
            "criterion",
            "source",
            "standard",
            "nights",
            "raw_count",
            "usable",
            "bootstrap",
            "sensitivity_shift",
        ):
            self.assertEqual(old[key], new[key])
        self.assertTrue(parity.same_measurement(old, new))
        self.assertTrue(new["witness_in_original_optical_box"])
        self.assertTrue(new["attainable_rate_in_survey_band"])
        self.assertGreater(new["eleven_eclipse_joint_chi2"], 19.68)

    def test_doppler_pairs_cancel_each_stars_velocity_zero(self):
        data = spectra.measurements()
        self.assertEqual(len(data), 24)
        for star in ("primary", "secondary"):
            points = [r for r in data if r["star"] == star]
            self.assertEqual([r["bin"] for r in points], list(range(12)))
            self.assertTrue(all(r["low"] < r["velocity"] < r["high"] for r in points))
            moved = [{**r, **{k: r[k] + 600 for k in ("low", "velocity", "high")}} for r in points]
            for a, b in zip(spectra.contrasts(points), spectra.contrasts(moved), strict=True):
                for key in ("observed", "low", "high"):
                    self.assertAlmostEqual(a[key], b[key])
        report = spectra.report()
        self.assertEqual(len(report["comparison"]["points"]), 12)
        self.assertLess(report["comparison"]["points"][3]["hajduch"], 0.0)
        self.assertGreater(report["comparison"]["points"][9]["hajduch"], 0.0)

    def test_tighter_optical_calibration_and_common_fixed_quarter(self):
        trial = clocks.survey()
        self.assertIn("brown_compressed_enclosure", trial)
        lo, hi = trial["brown_compressed_enclosure"]
        for r in trial["stellar_examples"]["brown"]:
            self.assertLessEqual(lo, r["rate"])
            self.assertGreaterEqual(hi, r["rate"])
        g = clocks.gravity()["quarter_shape_example"]
        self.assertLess(g["log_g"], 7.87)
        self.assertEqual(g["share"], trial["frozen_delayed_fraction"])
        measured = trial["metrics"]
        self.assertGreater(lo, measured["observed_high"])
        controls = trial["brown_mass_junction"]
        for key in ("inherited_zero_spin", "linked_one_error"):
            r = controls[key]
            self.assertLessEqual(measured["observed_low"], min(r["rate"], r["reference"]))
            self.assertGreaterEqual(measured["observed_high"], max(r["rate"], r["reference"]))
        lo, hi = controls["synchronous_all_returns"]
        self.assertTrue(measured["observed_low"] < lo < hi < measured["observed_high"])

    def test_strict_replays_reject_calibration_changes(self):
        for old, new, key in (
            (hot_star.gravity_report(), clocks.gravity(), "shape"),
            (survey_record.report(), clocks.survey(), "frozen_delayed_fraction"),
        ):
            for field, value in ((key, 0), ("criterion", "different acceptance criterion")):
                changed = deepcopy(new)
                changed[field] = value
                self.assertFalse(parity.same_measurement(old, changed))
        value = deepcopy(spectra.report())
        before = parity.fingerprint(value)
        value["comparison"]["points"][0]["observed_upper"] += 1
        self.assertNotEqual(parity.fingerprint(value), before)

    def test_keck_window_extrema_spend_each_missing_exposure_only_once(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse import (
            shutter,
        )

        a, b = [-0.32, 0.91, 1.3, -1.0], [0.2, 0.7, -0.8, 1.1]
        lo, hi = shutter.pair_interval(a, b, 2)
        brute = []
        for count in range(3):
            for cut in combinations(range(len(a) + len(b)), count):
                aa = [x for i, x in enumerate(a) if i not in cut]
                bb = [x for i, x in enumerate(b, len(a)) if i not in cut]
                brute.append((sum(aa) / len(aa) - sum(bb) / len(bb)) / 2)
        self.assertAlmostEqual(lo, min(brute))
        self.assertAlmostEqual(hi, max(brute))
        ledger = shutter.audit()
        self.assertEqual(
            (ledger["objects"], ledger["paper_count"], ledger["unknown_selection"]), (328, 317, 11)
        )
        self.assertEqual(len(ledger["models"]), 4)
        for v in ledger["models"]:
            for p in v["pairs"]:
                self.assertLessEqual(p["sine_range"][0], p["all_sine"])
                self.assertGreaterEqual(p["sine_range"][1], p["all_sine"])
        self.assertEqual(ledger["requested_52"], 329)
        for r in spectra.report()["archive_window_scores"]:
            self.assertLess(max(r["finite"], r["standard"]), 0.70)
