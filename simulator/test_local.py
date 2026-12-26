"""Implementation invariants and tests of the evidence runner itself."""

from fractions import Fraction as Q
from math import cos, pi, sin
from unittest import TestCase, TestLoader, TestResult
from unittest.mock import patch

from quantum.electron_current.hajduch_electron_current import (
    IMAG,
    ONE,
    mul,
    norm,
    phase,
)

from . import evidence, measurement_tests, protocols, standard
from .lab.providers import routes
from .local import ZERO, exchange, phase_shift, rotation
from .protocols import ramsey_receiver, two_photon_probabilities


class FiniteEventTests(TestCase):
    def test_exact_quarters_and_huge_local_counts(self):
        self.assertEqual(rotation(Q(10**70) + Q(1, 4)), IMAG)
        self.assertEqual(rotation(Q(-1, 4)), (0, -1))
        self.assertEqual(rotation(Q(10**70) + Q(1, 7)), rotation(Q(1, 7)))

    def test_requested_phase_accuracy_and_exact_norm(self):
        for bits in (6, 20, 38):
            for t in (Q(-17, 23), Q(1, 8), Q(1, 11), Q(9, 7)):
                r = rotation(t, bits)
                self.assertEqual(norm(r), 1)
                target = complex(cos(2 * pi * float(t)), sin(2 * pi * float(t)))
                self.assertLessEqual(abs(complex(*r) - target), 2 ** (-bits) + 2e-15)

    def test_exchange_ledger_and_reverse(self):
        state = [ONE, ZERO, ZERO]
        before = state.copy()
        sent = exchange(state, 0, 1, Q(1, 5))
        self.assertEqual(norm(state[1]), sent)
        self.assertEqual(norm(state[0]), 1 - sent)
        self.assertEqual(exchange(state, 0, 1, Q(-1, 5)), -sent)
        self.assertEqual(state, before)

    def test_disjoint_local_events_commute(self):
        a, b = phase(Q(1, 3))
        state = [(a, 0), ZERO, (0, b), ZERO]
        other = state.copy()
        exchange(state, 0, 1, Q(1, 7))
        exchange(state, 2, 3, Q(3, 11))
        exchange(other, 2, 3, Q(3, 11))
        exchange(other, 0, 1, Q(1, 7))
        self.assertEqual(state, other)
        self.assertEqual(sum(map(norm, state)), 1)

    def test_common_phase_is_unobservable(self):
        a = [ONE, ZERO]
        b = [phase(Q(2, 7)), ZERO]
        self.assertEqual(exchange(a, 0, 1, Q(1, 5)), exchange(b, 0, 1, Q(1, 5)))
        self.assertEqual(b[1], mul(phase(Q(2, 7)), a[1]))

    def test_subdivision_stays_within_angle_budget(self):
        a, b = [ONE, ZERO], [ONE, ZERO]
        exchange(a, 0, 1, Q(2, 9), bits=18)
        exchange(b, 0, 1, Q(1, 9), bits=18)
        exchange(b, 0, 1, Q(1, 9), bits=18)
        # Three per-event angular errors. A measurement probability differs by
        # at most twice the norm distance of the two normalized final vectors.
        self.assertLessEqual(abs(norm(a[1]) - norm(b[1])), Q(6, 2**18))

    def test_invalid_event_is_atomic(self):
        state = [ONE, ZERO]
        for i, j in ((0, 0), (-1, 0), (0, 2)):
            with self.assertRaises(ValueError):
                exchange(state, i, j, Q(1, 3))
        with self.assertRaises(TypeError):
            exchange(state, 0, 1, 0.1)
        with self.assertRaises(ValueError):
            phase_shift(state, 0, 1, bits=0)
        self.assertEqual(state, [ONE, ZERO])

    def test_receiver_analyser_detects_transferred_phase(self):
        self.assertLess(ramsey_receiver(0), Q(1, 10**12))
        self.assertGreater(ramsey_receiver(Q(1, 2)), 1 - Q(1, 10**12))

    def test_independent_labelled_transfers_generate_the_rung_rate(self):
        # Bits label mathematical slots; at most one can occupy the two-level emitter.
        # Act on the labelled space before reducing to a symmetric doublet.
        for photons in range(1, 16):
            amplitudes = {0: 1}
            for _ in range(2):
                after = {}
                for state, amplitude in amplitudes.items():
                    for j in range(photons):
                        flipped = state ^ (1 << j)
                        if flipped.bit_count() <= 1:
                            after[flipped] = after.get(flipped, 0) + amplitude
                amplitudes = after
            self.assertEqual(amplitudes, {0: photons})
            ratio = protocols.rung_rate_ratio(photons)
            half_width = Q(1, 1 << 41)
            self.assertLessEqual((ratio - half_width) ** 2, amplitudes[0])
            self.assertGreaterEqual((ratio + half_width) ** 2, amplitudes[0])
        self.assertEqual(protocols.first_swap_duration(24, 9), 8)

    def test_first_swap_requires_an_active_doublet_and_clock_calibration(self):
        for invalid in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                protocols.first_swap_duration(24, invalid)
        with self.assertRaises(ValueError):
            protocols.first_swap_duration(0, 2)

    def test_failed_pulses_leave_physical_mixture(self):
        ideal = two_photon_probabilities(Q(3, 8), Q(1, 4))
        self.assertEqual(two_photon_probabilities(1, 1, stage_survival=0), (1, 0, 0))
        eta = Q(3, 4)
        trial = two_photon_probabilities(Q(3, 8), Q(1, 4), stage_survival=eta)
        self.assertEqual(sum(trial), 1)
        self.assertTrue(all(x >= 0 for x in trial))
        self.assertEqual(trial[2], eta**2 * ideal[2])
        with self.assertRaises(ValueError):
            two_photon_probabilities(1, 1, stage_survival=2)


class EvidenceRunnerTests(TestCase):

    def test_published_replay_recognizes_later_additions_and_requires_every_original(
        self,
    ):
        from quantum.energy_exchange.shared_phase.replay import published_cases

        signed = {("ideal", "a"): "", ("ideal", "b"): ""}
        a, b, c = ({"case": name} for name in "abc")
        self.assertEqual(
            published_cases({"preparation": "ideal", "cases": [c, b, a]}, signed),
            [a, b],
        )
        for cases in ([a, c], [a, a, b], [a, a, c]):
            with self.assertRaises(ValueError):
                published_cases({"preparation": "ideal", "cases": cases}, signed)

    def test_every_registered_measurement_has_a_live_reproducer(self):
        suite = TestLoader().loadTestsFromTestCase(
            measurement_tests.PublishedMeasurements
        )
        with patch.object(
            measurement_tests.PublishedMeasurements, "check_record"
        ) as record:
            result = suite.run(TestResult())
        self.assertTrue(result.wasSuccessful(), result.errors + result.failures)
        self.assertCountEqual(
            [call.args[0] for call in record.call_args_list], list(routes("ideal"))
        )

    def test_changing_only_the_second_rung_is_detected(self):
        original_rate = protocols.rung_rate_ratio

        def changed_rate(photons, bits=32):
            return Q(1) if photons == 2 else original_rate(photons, bits)

        cycles = (Q(1, 2), Q(1, 4))
        original_yield = two_photon_probabilities(*cycles)[2]
        with patch("simulator.protocols.rung_rate_ratio", changed_rate):
            report = evidence.photon_number_timing()
            changed_yield = two_photon_probabilities(*cycles)[2]
        self.assertEqual(report["status"], "GAP")
        self.assertEqual(report["standard"]["status"], "PASS")
        self.assertNotEqual(changed_yield, original_yield)

    def test_frozen_phase_breaks_the_frequency_fixture(self):
        with patch("simulator.protocols.phase_shift", lambda *args: None):
            r = evidence.transferred_phase()
        self.assertEqual(r["status"], "GAP")
        self.assertEqual(r["standard"]["status"], "PASS")
        self.assertIsNone(r["comparison"]["hajduch_rmse"])
        self.assertIsNone(r["comparison"]["max_abs_model_difference"])
        self.assertGreater(r["comparison"]["standard_rmse"], 0)

    def test_every_fixture_scores_two_predictions_against_each_observation(self):
        for r in evidence.evaluate():
            c = r["comparison"]
            with self.subTest(case=r["case"]):
                self.assertTrue(r["standard"]["theory"])
                # The reference peak falls in the zero bin at two observed
                # delays. Retain the measured target for both channel choices.
                expected_missing = set()
                if r["case"] == "proton-echo-precession":
                    expected_missing = {
                        f"{run} group {index} from {ch} mean"
                        for run, index in (("ethanol-echo-2", 73), ("crotonate-echo-2", 17))
                        for ch in ("i", "q")
                    }
                for p in c["points"]:
                    if p["setting"] in expected_missing:
                        self.assertIsNotNone(p["observed"])
                        for key in ("hajduch", "standard", "hajduch_minus_observed",
                                    "standard_minus_observed", "hajduch_minus_standard"):
                            self.assertIsNone(p[key])
                        continue
                    self.assertEqual(p["hajduch_minus_observed"], p["hajduch"] - p["observed"])
                    self.assertEqual(p["standard_minus_observed"], p["standard"] - p["observed"])
                    self.assertEqual(p["hajduch_minus_standard"], p["hajduch"] - p["standard"])
                if expected_missing:
                    self.assertEqual({p["setting"] for p in c["points"] if p["hajduch"] is None},
                                     expected_missing)
                    self.assertIsNone(c["max_abs_model_difference"])
                else:
                    self.assertAlmostEqual(
                        c["max_abs_model_difference"],
                        max(abs(p["hajduch_minus_standard"]) for p in c["points"]),
                    )

    def test_relative_error_uses_signal_rms_and_handles_zero_observations(self):
        h = evidence.Score([4, 4], True, {})
        s = evidence.Score([3, 4], True, {})
        for obs in ([3, 4], [0, 0]):
            records = [evidence.Reading(str(i), y) for i, y in enumerate(obs)]
            c = evidence.paired_report(
                "test", "", "", "baseline", "fraction", records, h, s
            )["comparison"]
            if any(obs):
                self.assertAlmostEqual(c["hajduch_error_pct"], 20.0)
                self.assertEqual(c["standard_error_pct"], 0.0)
                self.assertAlmostEqual(c["model_distance_pct"], 20.0)
            else:
                self.assertIsNone(c["hajduch_error_pct"])
                self.assertIsNone(c["model_distance_pct"])
                self.assertIsNotNone(c["standard_rmse"])

    def test_trial_efficiency_is_common_and_standard_survives_candidate_change(self):
        original = evidence.photon_yield(trial=True)
        self.assertEqual(
            original["metrics"]["stage_survival"],
            original["standard"]["metrics"]["stage_survival"],
        )
        with patch("simulator.protocols.two_photon_target", return_value=0.0):
            broken = evidence.photon_yield(trial=True)
        self.assertEqual(broken["standard"], original["standard"])
        self.assertGreater(broken["comparison"]["rmse_hajduch_minus_standard"], 0.1)

    def test_clock_predictions_preserve_small_signals_and_frequency_ratio(self):
        for solver in (protocols.raised_clock_shift, standard.raised_clock_shift):
            with self.subTest(solver=solver):
                self.assertAlmostEqual(
                    float(solver(Q(4), Q(4), Q(1))), (1.5) ** 0.5 - 1
                )
                self.assertEqual(solver(Q(4), Q(4), Q(0)), 0)
                self.assertGreater(solver(Q(6_371_000), Q("0.33"), Q("0.00443")), 0)
        self.assertAlmostEqual(
            evidence.raised_clock()["standard"]["metrics"]["predicted_shift_1e17"],
            3.5983101,
            places=7,
        )

    def test_paired_block_reduction_matches_archived_overlaps(self):
        blocks = evidence.rows(evidence.HERE / "tomography_blocks.csv")
        old = evidence.rows(evidence.STUDIES / "tomography/results/overlaps.csv")
        for method in ("Wigner", "characteristic"):
            for target, col in [(1, "one_photon"), (2, "two_photon")]:
                means = [float(r[col]) for r in blocks if r["method"] == method]
                (r,) = (
                    r
                    for r in old
                    if r["method"] == method and int(r["target"]) == target
                )
                self.assertAlmostEqual(
                    sum(means) / len(means), float(r["finite_map_overlap"]), places=12
                )
