import json
import unittest
import numpy as np


class CosmicDraws(unittest.TestCase):
    def test_matched_independent_calibrations_and_disjoint_indices(self):
        from .cosmic_draws import draw
        from cosmology.expansion_rate.acoustic.recombination.evolve import controls

        normal = []
        for scale, label in (
            ("high", "galaxy electron"),
            ("red", "red-giant electron"),
        ):
            names, mean, cov = controls(label)
            value = draw(scale, 12)
            self.assertEqual(value, draw(scale, 12))
            normal.append(
                np.linalg.solve(
                    np.linalg.cholesky(cov), [value[n] - m for n, m in zip(names, mean)]
                )
            )
            self.assertNotEqual(value, draw(scale, 13))
        np.testing.assert_allclose(*normal, atol=1e-12)

    def test_same_draw_must_pass_all_six_windows_and_mc_interval_has_two_tails(self):
        from .cosmic_draws import decisions, frequency

        record = {
            "acoustic": {"chi2": 1},
            "candidate_sky": {"act": {"chi2": 1}, "desi": {"chi2": 1}},
            "methanol": {"predicted": 0, "measured": 0, "se": 1},
            "ytterbium": {"predicted": -3, "measured": 0, "se": 1},
            "firas": {"total_micro_y": 1.77, "limit": 15},
        }
        record["ytterbium"]["predicted"] = np.float64(-3)
        self.assertFalse(all(decisions(record, "candidate").values()))
        json.dumps(decisions(record, "candidate"), allow_nan=False)
        record["ytterbium"]["predicted"] = -1
        self.assertTrue(all(decisions(record, "candidate").values()))
        self.assertEqual(frequency(0, 128)["interval_95"][0], 0)
        self.assertLess(frequency(0, 128)["interval_95"][1], 0.03)
        self.assertEqual(frequency(128, 128)["interval_95"][1], 1)

    def test_frequency_reduction_counts_only_coincident_windows(self):
        from unittest.mock import patch
        from . import cosmic_draws as experiment

        inputs = []
        for i in range(experiment.SAMPLES):
            flags = dict.fromkeys(
                ("acoustic", "desi", "act", "firas", "methanol", "ytterbium"), True
            )
            flags["ytterbium"] = i % 2 == 0
            flags["acoustic"] = i % 4 != 0
            windows = {
                "decisions": {
                    "candidate": flags,
                    "standard": dict.fromkeys(flags, True),
                }
            }
            prediction = {"nominal": windows, **({"fine": windows} if i < 8 else {})}
            record = {
                "index": i,
                "seed": experiment.SEED,
                "parameters": experiment.draw("high", i),
                "by_exponent": {"29": prediction, "30": prediction},
            }
            inputs.append(
                ({"scale": "high", "index": i}, {"calibration-draw.json": record})
            )
        with patch.object(
            experiment, "parents", return_value=(inputs, {})
        ), patch.object(experiment, "evidence") as saved, patch.object(
            experiment, "verdict"
        ):
            experiment.summarize("high")
        results = saved.call_args.args[1]["results"]["29"]
        self.assertEqual(results["candidate"]["both_clocks"]["count"], 64)
        self.assertEqual(results["candidate"]["joint"]["count"], 32)
        self.assertEqual(results["standard"]["joint"]["count"], 128)
        self.assertEqual(results["candidate"]["refined_decision_changes"], [])
