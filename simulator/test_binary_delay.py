from fractions import Fraction as F
from gravity.compact_binary.j0651.records import T_SUN
from math import cos, pi, sqrt
from unittest import TestCase
from unittest.mock import patch

from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
    response,
    records,
)


class FiniteSourceDelay(TestCase):
    def test_signed_work_balances_two_shears_even_during_return(self):
        initial = [(0, 0), (0, 0)]
        history = initial
        work = light = 0
        negative = False
        for current in ((7, -4), (0, 1), (-2, 1), (3, 0), *initial):
            before = response.stored(history)
            history, step_work, outgoing = response.step(history, current)
            self.assertEqual(step_work - outgoing, response.stored(history) - before)
            self.assertGreaterEqual(outgoing, 0)
            negative |= step_work < 0
            work += step_work
            light += outgoing
        self.assertTrue(negative)
        self.assertEqual(work, light)
        self.assertEqual(response.stored(history), 0)

    def test_equal_contacts_circular_and_zero_delay(self):
        for delay in (0, 1, 5, 23):
            band = response.transmission("0", 51, delay)
            self.assertAlmostEqual(band[0], cos(2 * pi * delay / 51) ** 2, places=12)
        self.assertLess(response.weights(".6171340")[1], 1e-10)
        self.assertEqual(response.transmission(".6171340", 51, 0), (1.0, 1.0))

    def test_constant_and_short_positive_histories_excluded_on_original_mass(self):
        bound = records.frequency_bound()
        self.assertLess(bound["j_upper"], bound["d_lower"])
        self.assertGreater(bound["span_seconds_lower"], 36000)
        self.assertGreater(bound["j_span_seconds_lower"], 200)
        self.assertLess(records.crossing(".102424061371", 2.2), 10)

    def test_body_support_limits_the_second_harmonic(self):
        limits = records.source_size()
        self.assertGreater(
            limits["power_lower"], records.frequency_bound()["j_power_max"]
        )
        self.assertGreater(
            limits["required_wd_light_seconds"], limits["max_wd_light_seconds"]
        )

    def test_fit_does_not_consume_eccentric_targets(self):
        fit = records.calibration()
        self.assertLess(abs(fit["j_prediction"] - fit["j_target"]), 1e-9)
        self.assertGreaterEqual(fit["d_prediction"], fit["d_band"][0])
        self.assertLessEqual(fit["d_prediction"], fit["d_band"][1])
        self.assertGreater(
            fit["seconds"], records.frequency_bound()["span_seconds_lower"]
        )

    def test_eccentric_orbits_distinguish_the_frozen_rules(self):
        for name in ("b1913", "j1757"):
            with self.subTest(name=name):
                short = records.orbit_report(name, "crossing")
                long = records.orbit_report(name, "calibrated")
                self.assertEqual(short["standard"], long["standard"])
                self.assertGreater(short["power_band"][0], 0.99)
                self.assertLess(long["power_band"][1], 0.99)
                self.assertLess(long["comparison"]["points"][0]["standard"], 0)

    def test_multiple_material_times_exchange_energy_locally(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            material,
        )

        taps = (F(1, 2), F(1, 3), 0, F(1, 6))
        right = left = (F(0),) * (len(taps) - 1)
        for u in (3, -2, 7, -1, 0, 9, 0, 0, 0):
            old = sum(x * x for x in (*right, *left)) / 2
            right, left, work, flux = material.line_step(taps, right, left, u)
            new = sum(x * x for x in (*right, *left)) / 2
            self.assertEqual(work, flux + new - old)
        self.assertEqual(new, 0)
        self.assertGreater(work + flux + old, 0)

    def test_material_return_uses_both_components_of_the_orbit(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            material,
        )

        p = 1000
        self.assertEqual(material.power("0", p, [(0, 0.5), (0, 0.5)]), (1.0, 1.0))
        for t in (30, 280):
            inputs = [(0, 0.5), (t, 0.2), (t, 0.3)]
            self.assertAlmostEqual(
                sum(material.power("0", p, inputs)) / 2,
                cos(2 * pi * t / p) ** 2,
                places=12,
            )
        self.assertAlmostEqual(
            material.kelvin_time(1, 4 * material.SOLAR_TIME),
            2 * pi * (5 * 64 / 4) ** 0.5 * material.SOLAR_TIME,
        )

    def test_hot_star_prediction_is_independent_of_a_chirp_calibrated_mass(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            hot_star,
        )

        p, q, r1, r2 = 414.0, 0.4, 0.14, 0.28
        for scale in (0.5, 1.3):
            a = 2.1 * scale
            omega = 2 * pi / p
            total = omega**2 * a**3 / T_SUN
            from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
                material,
            )

            taps = material.contacts(
                total / (1 + q), q * total / (1 + q), r1 * a, r2 * a
            )
            factor = sum(material.power("0", p, taps)) / 2
            self.assertAlmostEqual(factor, hot_star.shape_power(q, r1, r2), places=12)
            g = hot_star.gravity_from_decay(
                p, q, r1, hot_star.decay_from_axis(p, q, a) * factor, factor
            )
            self.assertAlmostEqual(
                g, omega**2 * a * 299792458 * 100 / ((1 + q) * r1 * r1), places=5
            )

    def test_hot_star_bound_excludes_all_two_error_calibrations(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            hot_star,
        )

        r = hot_star.gravity_report()
        self.assertGreater(r["required_cgs"][0], r["observed_upper_cgs"])
        self.assertGreater(r["nonradiative_fraction_lower"], 0.4)
        self.assertEqual((r["status"], r["standard"]["status"]), ("GAP", "PASS"))

    def test_material_qualification_and_eclipse_sensitivity(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            material,
        )

        good, bad = material.j0348_report(), material.j0651_report()
        self.assertEqual((good["status"], good["standard"]["status"]), ("PASS", "GAP"))
        self.assertEqual(good["witness"]["log_g"], good["nominal"]["log_g"])
        self.assertGreater(bad["metrics"]["square_lower"], bad["metrics"]["threshold"])
        self.assertLess(
            bad["two_error_witness"]["chi_square"], bad["metrics"]["threshold"]
        )
        self.assertLess(
            bad["stellar_error_control"]["fixed_absolute_1p7e12_square"],
            bad["metrics"]["threshold"],
        )
        self.assertEqual(bad["journal"]["count"], 11)

    def test_one_shared_material_fraction_over_an_interval(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            fraction,
        )

        result = fraction.compatibility()
        self.assertGreater(result["fraction"][1] - result["fraction"][0], 0.019)
        for record in result["interval_tests"].values():
            self.assertTrue(record["inside"])
        self.assertGreater(result["journal_square_lower"], 19.675)
        self.assertGreater(result["central_j1539_log_g"][0], 7.87)

    def test_survey_scores_the_previously_compatible_fraction(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            survey_record,
        )

        r = survey_record.report()
        self.assertEqual((r["status"], r["standard"]["status"]), ("GAP", "PASS"))
        self.assertLess(
            r["metrics"]["observed_high"], min(r["two_error_family_enclosure"])
        )
        self.assertTrue(
            r["metrics"]["observed_low"]
            < r["prompt_witness"]["rate"]
            < r["metrics"]["observed_high"]
        )
        self.assertEqual((r["raw_count"], r["usable"], r["nights"]), (1475, 1340, 539))

    def test_survey_predicts_both_rates_without_archived_forecasts(self):
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            survey_record,
        )

        archive = survey_record.HERE / "results" / "survey-fit.json"
        fit = json.loads(archive.read_text())
        del fit["rates"], fit["checks"]
        with TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "results").mkdir()
            (root / "results" / "survey-fit.json").write_text(json.dumps(fit))
            survey_record.report.cache_clear()
            self.addCleanup(survey_record.report.cache_clear)
            with patch.object(survey_record, "HERE", root):
                point = survey_record.report()["comparison"]["points"][0]

        # An independent calculation in SI using the closed-form circular decay.
        period = records.eclipses.reduction("journal")[2]
        gm_sun = 1.3271244e20
        m1, m2 = 0.26, 0.50
        chirp_mass = (m1 * m2) ** (3 / 5) / (m1 + m2) ** (1 / 5)
        prompt = -(192 * pi / 5) * (
            2 * pi * gm_sun * chirp_mass / (299792458**3 * period)
        ) ** (5 / 3)
        self.assertAlmostEqual(point["standard"], prompt * 1e12, delta=1e-8)

        # Average the squared outgoing wave over eight equally spaced phases.
        # This integrates a squared sinusoid exactly over its cycle.
        lags = [
            2 * pi * sqrt(5 * (radius * 695700000) ** 3 / (4 * gm_sun * mass))
            for mass, radius in ((m1, 0.0371), (m2, 0.0142))
        ]
        contacts = (
            (0, 0.75),
            (lags[0], 0.25 * m2 / (m1 + m2)),
            (lags[1], 0.25 * m1 / (m1 + m2)),
        )
        waves = [
            sum(w * cos(2 * pi * i / 8 - 4 * pi * t / period) for t, w in contacts)
            for i in range(8)
        ]
        relative_power = 2 * sum(wave**2 for wave in waves) / len(waves)
        self.assertAlmostEqual(
            point["hajduch"], prompt * relative_power * 1e12, delta=1e-8
        )

    def test_survey_zero_stellar_delays_recover_prompt_decay_on_the_same_clock(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            material,
            survey_record,
        )

        measured_case = survey_record.report()["comparison"]["points"][0]
        survey_record.report.cache_clear()
        self.addCleanup(survey_record.report.cache_clear)
        with patch.object(material, "kelvin_time", lambda mass, radius: 0.0):
            zero_delay = survey_record.report()["comparison"]["points"][0]

        self.assertEqual(zero_delay["observed"], measured_case["observed"])
        self.assertEqual(zero_delay["standard"], measured_case["standard"])
        self.assertAlmostEqual(
            zero_delay["hajduch"], measured_case["standard"], delta=1e-10
        )
        self.assertLess(zero_delay["hajduch"], measured_case["hajduch"])

    def test_all_delays_and_finite_short_delay_moment(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import study

        r = study.cover(30, ("j0348", "j0737", "b1913", "j1757"))
        self.assertEqual(r["unresolved_intervals_s"], [])
        for name in ("b1913", "j1757"):
            m = study.short_prediction(name)
            self.assertLess(abs(m["full"] - m["approximation"]), m["error_bound"])
            self.assertLess(m["rate_error_bound_fs"], 0.00018)

    def test_weaker_example_is_a_retrospective_compatibility_witness(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            fraction,
            survey_record,
        )

        r = fraction.compatibility(
            beta=(0.115, 0.125),
            j_mass=0.166,
            j_ratio=11.44,
            hot_radius=0.139,
            eclipse_star=(0.335, 0.558, 0.0377, 0.0142, 1),
        )
        self.assertTrue(all(v["inside"] for v in r["interval_tests"].values()))
        measurement = survey_record.report()
        self.assertTrue(
            fraction.inside(
                [v * 1e12 for v in r["j0651_late_pdot"]], measurement["bootstrap"]
            )["inside"]
        )
        self.assertGreater(
            min(measurement["fastest_endpoints_beta_20pct_to_one"]),
            measurement["metrics"]["observed_high"],
        )

    def test_archive_snapshot_and_mid_exposure_control(self):
        import csv, hashlib, json
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            survey_record,
        )

        root = survey_record.HERE / "results"
        meta = json.loads((root / "survey-fit.json").read_text())
        self.assertEqual(
            hashlib.sha256((root / "ztf.csv").read_bytes()).hexdigest(),
            meta["raw_sha256"],
        )
        with (root / "survey-photometry.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len({r["expid"] for r in rows}), meta["usable_rows"])
        self.assertLess(meta["hjd_check_max_seconds"], 0.016)
        self.assertEqual(
            meta["header_checks"][0]["header_mjd"],
            meta["header_checks"][0]["catalog_mjd"],
        )

    def test_published_stellar_masses_and_radius_exclude_the_full_share_range(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            survey_record,
        )

        r = survey_record.report()["optical_calibrations"]
        self.assertLess(
            r["j0348_slowest_at_most_six_percent_fs"], r["j0348_observed_fs"][0]
        )
        self.assertGreater(
            min(r["j0651_fastest_at_six_and_hundred_percent"]), r["survey_band"][1]
        )
        self.assertTrue(
            r["survey_band"][0]
            < r["j0651_prompt_example"]["rate"]
            < r["survey_band"][1]
        )
