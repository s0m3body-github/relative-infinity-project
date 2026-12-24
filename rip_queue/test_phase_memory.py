import json
from pathlib import Path
import unittest

import numpy as np

from . import phase_memory as memory
from .phase_memory import phase_columns, phase_factor, reference_mask


class PhaseMemory(unittest.TestCase):
    def test_completed_five_energy_experiment_and_whole_beam_holdout(self):
        data = json.loads(
            Path("repo/continuity/hydrogen-phase-tests.json").read_bytes()
        )
        first, second = (data["wave_inputs"][h] for h in ("brain-d1", "brain-d2"))
        self.assertEqual((len(first), len(second)), (36, 35))
        self.assertTrue(first.keys().isdisjoint(second))
        self.assertEqual(len(set(first.values()) | set(second.values())), 71)
        self.assertLess(data["checks"]["max_elimination_defect"], 1e-7)
        self.assertLess(data["checks"]["max_flux_defect"], 2e-6)
        self.assertLess(data["checks"]["max_column_change"], 1e-7)
        grids = data["phase_grid"]
        self.assertEqual(set(grids), {"hundred", "old-constant"})
        for name, grid in grids.items():
            self.assertEqual(sum(f["candidates"] for f in grid.values()), 3577)
            for fit in grid.values():
                self.assertEqual(fit["eligible"], 0)
                self.assertEqual(
                    set(fit["training"]), {"16.5", "30.0", "50.0", "100.0"}
                )
                self.assertEqual(fit["best"]["training_total"], 93)
                if name == "hundred":
                    self.assertEqual(fit["best"]["training_pass"], 81)
        disk = data["disk"]["hundred"]
        self.assertLess(disk["10"]["excitation"][1], 6.604)
        self.assertLess(disk["140"]["s_over_p"][1], 1.53)
        self.assertEqual(len(data["anchored"]["eligible"]), 6)
        holdout = data["other"]["other-beams"]
        self.assertEqual((holdout["eligible"], holdout["passed_all"]), (1033, 0))
        beams = data["new_beams"]
        self.assertEqual(beams["50.0"]["two-beam"]["priority_pass"], 26)
        for profile, expected in (
            ("three-beam", [30, 7, 28, 38, 17]),
            ("other-beams", [30, 12, 28, 14, 23]),
        ):
            energies = ("16.5", "30.0", "50.0", "54.4", "100.0")
            self.assertEqual(
                [beams[e][profile]["priority_pass"] for e in energies], expected
            )

    def test_return_disk_bounds_full_signed_complex_grid(self):
        from .replay_g_return import envelopes
        from .interior_detector import observables

        rng = np.random.default_rng(413)
        speed = np.array([1.0, 0.8, 0.8, 0.8])
        base = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        delta = (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) / 10
        z = np.r_[0.0, 1.5 * np.exp(1j * np.arange(500) * 0.17)]
        table = observables(base + z[:, None, None] * delta, speed)
        limits = envelopes((speed, base, delta))
        for key, (lo, hi) in limits.items():
            self.assertGreaterEqual(min(table[key]), lo - 1e-12)
            self.assertLessEqual(max(table[key]), hi + 1e-12)

    def test_disjoint_grids_include_unchanged_and_unrotated_controls(self):
        for law, count, size in (
            ("constant-phase", 1, 1 + 15 * 66),
            ("transit-phase", 4, 1 + 8 * 18 * 17),
            ("causal-pole", 4, 1 + 8 * 17),
        ):
            parts = [memory.grid(law, i) for i in range(count)]
            all_trials = [x for part in parts for x in part]
            self.assertEqual(len(set(all_trials)), size)
            self.assertEqual(len(all_trials), size)
            self.assertIn((0, 0, 0), all_trials)
            self.assertIn((1, 0, 0), all_trials)
            if law == "causal-pole":
                self.assertTrue(all(phase == 0 for _, phase, _ in all_trials))
            with self.assertRaises(ValueError):
                memory.grid(law, count)

    def test_training_ignores_held_detector_and_uses_asymmetric_printed_widths(self):
        class Fake:
            rows = [
                dict(
                    data=dict(observed=2.0, lower=1.0, upper=4.0), bars=2.0, reference=v
                )
                for v in (1, 10)
            ]

            def predict(self, z):
                return np.column_stack((2 + z.real, 100 - z.real))

        beams = {e: Fake() for e in memory.ENERGIES}
        beams[memory.HELD] = None
        fits = memory.rank(beams, "constant-phase", [(1, np.pi, 0), (1, 0, 0)])
        self.assertEqual([x["training_max"] for x in fits], [0.25, 0.5])
        self.assertEqual(fits[0]["training_total"], 4)
        self.assertEqual(fits[0]["phase"], 0)
        self.assertTrue(all("forecast" not in x for x in fits))

    def test_incomplete_low_columns_are_rejected(self):
        col = [0, 1, [1.0, 0.0], [0.0, 1.0], 0.25]
        with self.assertRaises(ValueError):
            phase_columns([col], [(1.0, [col, col], [col])], 1)

    def test_constant_factor_is_energy_independent(self):
        self.assertEqual(
            phase_factor("constant-phase", 30, 1, 0.4, 2),
            phase_factor("constant-phase", 100, 1, 0.4, 2),
        )

    def test_transit_phase_changes_with_energy(self):
        self.assertNotEqual(
            phase_factor("transit-phase", 30, 1, 0, 1),
            phase_factor("transit-phase", 100, 1, 0, 1),
        )

    def test_phase_columns_preserve_born_term_and_apply_complex_return(self):
        base = [[0, 1, [1.0, 0.0], [0.0, 1.0], 0.25]]
        small = [[0, 1, [1.0, 0.0], [0.0, 0.0], 0.25]]
        large = [[0, 1, [2.0, 0.0], [0.0, 0.0], 0.25]]
        out = phase_columns(base, [(1.0, small, large)], 1j)
        self.assertEqual(out[0][2], [1.0, 1.0])
        self.assertEqual(out[0][3], [0.0, 1.0])
        self.assertEqual(out[0][4], 0.25)

    def test_reference_mask(self):
        rows = [
            {
                "data": {"observed": 1.0, "lower": 0.5, "upper": 1.5},
                "bars": 1.0,
                "reference": 1.0,
            },
            {
                "data": {"observed": 1.0, "lower": 0.5, "upper": 1.5},
                "bars": 1.0,
                "reference": 2.0,
            },
        ]
        np.testing.assert_array_equal(reference_mask(rows), [True, False])

    def test_numpy_values_are_json_serializable_after_normalization(self):
        from .g_return import jsonable

        value = jsonable({"integer": np.int64(4), "array": np.array([1.5, 2.5])})
        self.assertEqual(
            json.loads(json.dumps(value)), {"integer": 4, "array": [1.5, 2.5]}
        )
