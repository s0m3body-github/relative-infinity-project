"""Hydrogen count ratios, independently measured absolute fluxes and finite detector support."""

import csv
import unittest

from quantum.electron_current.collision_light.response import experiment
from quantum.electron_current.collision_light import records
from simulator import parity


class CollisionResponse(unittest.TestCase):
    def test_external_gain_preserves_the_three_pointwise_excitation_counterexamples(
        self,
    ):
        from simulator.evidence import evaluate
        from synthesis.counterexamples.components import decisions

        (report,) = evaluate(case="hydrogen-calibrated-excitation-angle")
        controls = decisions(report)
        self.assertEqual(len(controls), 37)
        self.assertEqual(sum(s for _, _, s in controls), 24)
        self.assertEqual(
            [n for n, h, s in controls if s and not h],
            ["54 eV, 20 deg", "54 eV, 100 deg", "54 eV, 130 deg"],
        )
        cases = report["scale_requirements"]
        self.assertEqual(
            [
                p["angle_deg"]
                for p in cases
                if p["minimum_intensity"] > p["energy_capacity_upper"]
            ],
            [20, 100],
        )
        self.assertTrue(all(p["energy_capacity_upper"] < 1.061 for p in cases))

    def test_external_gain_replays_six_ratios_and_carries_its_own_calibration(self):
        from simulator.evidence import evaluate

        (report,) = evaluate(case="hydrogen-mixture-calibrated-ratio")
        self.assertEqual(
            (report["status"], report["standard"]["status"]), ("PASS", "PASS")
        )
        self.assertEqual(report["metrics"]["within"], 6)
        self.assertEqual(len(report["excitation_calibration"]["observations"]), 25)
        self.assertEqual(
            sum(
                p["inside_for_entire_calibration_envelope"]
                for p in report["calibration_envelope"]
            ),
            2,
        )
        self.assertFalse(parity.same_measurement(experiment.ratio_report(), report))

    def test_external_calibration_changes_finite_excitation_and_keeps_the_elastic_output(
        self,
    ):
        from math import sqrt
        from quantum.electron_current.collision_light.response import (
            redistribution as red,
        )
        from quantum.electron_current.collision_light import readout

        self.assertAlmostEqual(red.solve_scale(4, 4, 4, 4.12), sqrt(1.03))
        p = experiment.COLUMNS / "target34.json"
        original = readout.archive(p)
        fitted, lower, upper = red.calibration(p)
        self.assertLess(lower, 1)
        self.assertLess(1, fitted)
        self.assertLess(fitted, upper)
        self.assertGreater(red.capacity(original)[0], fitted**2)
        updated = red.redistribute(original, fitted)
        for angle in (30, 45, 60):
            new = readout.intensities(updated, 100, angle)
            self.assertEqual(
                new["elastic"], records.prediction(100, angle, p)["elastic"]
            )
            a, b, c = red.quadratic(original, 100, angle)
            self.assertAlmostEqual(
                new["excitation"],
                a + 2 * (fitted - 1) * b + (fitted - 1) ** 2 * c,
                places=12,
            )
        self.assertEqual(
            red.redistribute(original, 1)["partials"], original["partials"]
        )
        with self.assertRaises(ValueError):
            red.redistribute(original, 2)

    def test_graphical_error_on_the_140_degree_photon_correlation(self):
        from quantum.electron_current.collision_light.response import correlation

        lo, hi = correlation.upper_edge(140, pixels=2)
        self.assertAlmostEqual(hi - lo, 12 / 966.7)
        self.assertTrue(0.18488 < lo < 0.19544 < hi < 0.20676)
        rows = {r["orbitals"]: r for r in correlation.transfer()}
        self.assertEqual(
            [rows[n]["ratios_inside"] for n in (18, 24, 34, 36)], [6, 4, 4, 6]
        )
        self.assertLess(rows[24]["predicted_real"], lo)
        self.assertGreater(rows[36]["predicted_real"], hi)
        self.assertTrue(lo < rows[18]["predicted_real"] < hi)

    def test_the_two_larger_targets_keep_their_full_scores_and_priority_elastic_readings(
        self,
    ):
        from synthesis.counterexamples.components import decisions

        old = experiment.elastic_report()
        for name, count, elastic in (("target34", 4, 27), ("target36", 6, 29)):
            path = experiment.COLUMNS / (name + ".json")
            ratio = records.collision("ratio", path)
            self.assertEqual(
                (ratio["metrics"]["within"], ratio["standard"]["metrics"]["within"]),
                (count, 6),
            )
            absolute = experiment.elastic_report(path)
            self.assertTrue(parity.same_measurement(old, absolute))
            self.assertEqual(absolute["metrics"]["within"], elastic)
            points = decisions(absolute)
            self.assertEqual(sum(s for _, _, s in points), 25)
            self.assertTrue(all(h for _, h, s in points if s))
        self.assertEqual(
            parity.COMPONENT_REPLAYS[old["case"]], "hydrogen-target-elastic-flux"
        )

    def test_amplitude_change_needed_to_cross_the_ratio_boundary(self):
        from math import hypot, sqrt

        # Two measured-channel norms span the extremal plane even for complex spins.
        n, x, edge = 0.061768, 0.00353819, 17.2
        a, b, slope = sqrt(n), sqrt(x), sqrt(edge)
        closest_b = (slope * a + b) / (1 + edge)
        relative = hypot(a - slope * closest_b, b - closest_b) / hypot(a, b)
        self.assertAlmostEqual(
            experiment.amplitude_distance(n / x, edge), relative, places=14
        )
        self.assertTrue(0.0016 < relative < 0.0018)
        self.assertEqual(experiment.amplitude_distance(4, 4), 0)
        self.assertAlmostEqual(experiment.amplitude_distance(0, 3), sqrt(3) / 2)

    def test_separate_count_rates_mix_before_division(self):
        points = [(2, 1, 1), (12, 3, 1)]
        self.assertAlmostEqual(experiment.mix_counts(points), 3.5)
        for bad in ([], [(1, 1, -1)], [(1, 0, 1)]):
            with self.assertRaises(ValueError):
                experiment.mix_counts(bad)

    def test_measured_absolute_channels_keep_both_campaigns(self):
        r = experiment.elastic_report()
        points = r["comparison"]["points"]
        self.assertEqual(len({p["setting"] for p in points}), len(points))
        rows = [p for p in points if p["setting"].endswith("100 eV, 60 deg")]
        self.assertEqual([p["observed"] for p in rows], [0.0722, 0.074])
        self.assertEqual([p["observed_se"] for p in rows], [0.0071, 0.008])
        self.assertEqual([p["standard"] for p in rows], [0.0624, 0.0624])
        self.assertTrue(all(0.061 < p["hajduch"] < 0.063 for p in rows))
        self.assertEqual(len({p["source"] for p in rows}), 2)

    def test_same_six_original_ratios_under_both_independently_specified_target_spaces(
        self,
    ):
        old = records.collision("ratio")
        with (experiment.HERE / "targets.csv").open(newline="") as stream:
            targets = list(csv.DictReader(stream))
        for counts in (experiment.F_TARGET, experiment.D_TARGET):
            self.assertEqual(len([r for r in targets if r["target"] == counts]), 6)
        result = experiment.ratio_report()
        self.assertTrue(parity.same_measurement(old, result))
        self.assertEqual(
            [p["observed"] for p in result["comparison"]["points"]],
            [11.4, 14.5, 14.8, 25.4, 28.8, 35.8],
        )
        for p in result["comparison"]["points"]:
            self.assertAlmostEqual(
                p["hajduch"], p["elastic"] / p["excitation"], places=12
            )

    def test_partial_wave_diagnostic_retains_all_higher_waves_and_spin_channels(self):
        from quantum.electron_current.collision_light.response import benchmark
        from quantum.electron_current.collision_light import readout
        from math import pi, sqrt

        run = readout.archive(records.NOMINAL)
        original = run["partials"]["100.0"]
        modified = benchmark.replace_low(run, "80", {"1s", "2s", "2p"})
        changed = modified["partials"]["100.0"]
        self.assertEqual(len(benchmark.entries()), 38)
        k = sqrt(200 / readout.HARTREE_EV)
        self.assertAlmostEqual(
            complex(*changed["0"]["columns"][0][2]) / (-2j * pi * k),
            complex(-0.0440, -0.0391),
            places=14,
        )
        self.assertEqual(original["5"], changed["5"])
        self.assertNotEqual(original["0"], changed["0"])
        self.assertEqual(
            readout.archive(records.NOMINAL)["partials"]["100.0"]["0"], original["0"]
        )

    def test_mixture_uses_separately_calibrated_densities_and_published_point_reference(
        self,
    ):
        from quantum.electron_current.collision_light.response import mixture

        raw = list(mixture.measurements())
        self.assertEqual([r["angle_deg"] for r in raw], list(range(5, 130, 5)))
        self.assertTrue(all(r["lower"] < r["observed"] < r["upper"] for r in raw))
        self.assertEqual(sum(r["cco"] is not None for r in raw), 12)
        report = mixture.report()
        self.assertEqual(len(report["comparison"]["points"]), 12)
        self.assertEqual(
            report["density_calibration"], {"energy_eV": 200, "angle_deg": 25}
        )
        p = next(
            p
            for p in report["comparison"]["points"]
            if p["setting"] == "100 eV, 60 deg"
        )
        self.assertAlmostEqual(p["standard"], 0.00415)
        self.assertTrue(0.0032 < p["observed"] < 0.0039)

    def test_support_excludes_every_positive_common_angular_weight_at_the_three_energies(
        self,
    ):
        rows = [
            r
            for r in records.rows(experiment.HERE / "support.csv")
            if int(r["energy_eV"]) in (99, 100, 101) and int(r["angle_deg"]) == 60
        ]
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(float(r["excited_lower"]) > 0 for r in rows))
        cutoff = 14.8 + 3 * 0.8
        self.assertGreater(min(float(r["ratio_lower"]) for r in rows), cutoff)
        # Recheck extrema at the angular edges as well as the centers using standalone amplitudes.
        for r in rows:
            e = int(r["energy_eV"])
            path = (
                records.NOMINAL if e == 100 else experiment.COLUMNS / "sidebands.json"
            )
            for angle in (55, 60, 65):
                point = records.prediction(e, angle, path)
                self.assertLess(float(r["ratio_lower"]), point["ratio"])
                self.assertLess(point["ratio"], float(r["ratio_upper"]))
                self.assertLess(float(r["excited_lower"]), point["excitation"])

    def test_later_excitation_and_earlier_ratio_keep_separate_verdicts(self):
        from quantum.electron_current.collision_light.response import mixture
        from synthesis.counterexamples.components import decisions

        report = mixture.report()
        parts = decisions(report)
        self.assertEqual(
            (len(parts), sum(h for _, h, _ in parts), sum(s for _, _, s in parts)),
            (12, 12, 10),
        )
        self.assertEqual(records.collision("ratio")["status"], "GAP")
        rows = list(mixture.measurements())
        within = sum(
            abs(
                mixture.signed_error(
                    records.prediction(100, r["angle_deg"])["excitation"], r
                )
            )
            <= 2
            for r in rows
        )
        self.assertEqual(within, 25)

    def test_original_table_two_retains_the_three_correlated_molecular_corrections(
        self,
    ):
        from quantum.electron_current.collision_light.response import original

        rows = list(original.reductions(records.NOMINAL))
        self.assertEqual(len(rows), 18)
        at60 = [r for r in rows if r["energy_eV"] == 100 and r["angle_deg"] == 60]
        self.assertEqual(
            [(r["observed"], r["quoted"]) for r in at60],
            [(14.8, 0.8), (14.9, 0.8), (14.8, 1.1)],
        )
        self.assertEqual([r["candidate_inside"] for r in at60], [False, False, True])
        self.assertEqual({r["reference_1987"] for r in at60}, {17.5})
        self.assertEqual({r["reference_1990"] for r in at60}, {15.0})
        ref = original.historical()
        self.assertEqual(sum(r["reference_1987_inside"] for r in ref), 3)
        self.assertEqual(sum(r["reference_1990_inside"] for r in ref), 6)

    def test_inverse_dissociation_returns_the_same_recorded_peak_area(self):
        from quantum.electron_current.collision_light.response import original

        for delta in (0.75, 0.79):
            raw = 14.8 * original.molecular_factor(delta, 0.77)
            needed = original.dissociation(raw, 17.45761387088008, 0.77)
            self.assertAlmostEqual(
                raw / original.molecular_factor(needed, 0.77), 17.45761387088008
            )
            self.assertGreater(needed - delta, 0.13)

    def test_published_absolute_two_error_ranges_can_be_disjoint(self):
        from quantum.electron_current.collision_light.response import mixture

        comparisons = list(mixture.older_overlap())
        self.assertEqual(len(comparisons), 9)
        self.assertEqual(
            [r["angle_deg"] for r in comparisons if r["minimum_gap"] > 0], [60, 70, 100]
        )
        r = next(r for r in comparisons if r["angle_deg"] == 60)
        self.assertAlmostEqual(r["older_lower"], 0.00505)
        self.assertGreater(r["minimum_gap"], 0.00033)
