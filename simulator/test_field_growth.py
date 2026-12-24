"""Conservation and measured records for the electron-coupled field perturbations."""

from fractions import Fraction as F
from unittest import TestCase

from cosmology.expansion_rate.acoustic.recombination.supplies.growth import exchange


class GrowthTests(TestCase):
    def test_covariance_transfers_shared_noise_and_fits_only_short_scales(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.growth import (
            conditioning,
        )

        # y = b^2 * shape + offset; the withheld observation never enters the fit.
        info = {
            "training": [5.0, 9.0, 13.0],
            "precision": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            "cross": [[0.3, 0, 0]],
            "conditional_cov": [[0.91]],
        }
        templates = [[0, 0, 0, 0], [0, 0, 0, 0], [1, 2, 3, 4], [1, 1, 1, 1]]
        r = conditioning.forecast(info, templates)
        self.assertAlmostEqual(r["bias"], 2.0)
        self.assertAlmostEqual(r["nuisance"][0], 1.0)
        self.assertAlmostEqual(r["predicted"][0], 17.0)
        self.assertGreater(r["measurement_cov"][0][0], 0.91)

    def test_linearized_field_and_baryons_exchange_energy_and_momentum(self):
        state = {
            "a": F(2, 3),
            "hubble": F(7, 11),
            "mass2": F(5, 9),
            "coefficient": F(2, 7),
            "field": F(5, 8),
            "velocity": F(-3, 4),
            "density": F(7, 4),
            "delta_n": F(-2, 3),
            "theta": F(7, 13),
            "wave2": F(3, 5),
            "delta_x": F(4, 9),
            "delta_v": F(2, 11),
            "metric_rate": F(-1, 4),
        }
        ledger = exchange.balance(**state)
        self.assertEqual(
            (ledger["energy_residual"], ledger["momentum_residual"]), (0, 0)
        )
        self.assertNotEqual(ledger["force"], 0)
        self.assertNotEqual(ledger["density_work"], 0)
        self.assertNotEqual(ledger["omitted_force_residual"], 0)

    def test_scalar_entropy_and_number_density_at_an_initial_quiet_boundary(self):
        self.assertEqual(
            exchange.mass_density_contrast(F(2), F(1, 3), F(3), F(0)), F(2, 3)
        )
        self.assertEqual(
            exchange.mass_density_contrast(F(2), F(1, 3), F(3), F(1, 7)), F(23, 21)
        )

    def test_survey_predictions_replay_windows_training_and_external_errors(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.growth import (
            records,
        )

        archive = records.archive()
        for detector, case in (("desi", records.galaxies), ("act", records.lensing)):
            result = case()
            self.assertEqual(len(result["comparison"]["points"]), 10)
            for name, side in zip(
                records.MODELS, (result, result["standard"]), strict=True
            ):
                expected = archive["models"][name][detector + "_score"]
                self.assertAlmostEqual(
                    side["metrics"]["chi2"], expected["chi2"], places=7
                )
                self.assertAlmostEqual(
                    side["metrics"]["fixed_inputs_chi2"],
                    expected["nominal_chi2"],
                    places=7,
                )
            for point in result["comparison"]["points"]:
                self.assertAlmostEqual(
                    point["hajduch_minus_standard"],
                    point["hajduch_minus_observed"] - point["standard_minus_observed"],
                )
        self.assertEqual(
            (records.galaxies()["status"], records.lensing()["status"]), ("PASS", "GAP")
        )

    def test_distance_scale_and_normalization_change_the_period_comparison(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.growth import (
            records,
        )

        s = records.archive()
        self.assertLess(
            max(v["act"] for v in s["period_distances"]["high d=16"].values()), 0.46
        )
        dense = s["period_distances"]["high d=1"]["1e-31-d1:1e-29-d1"]
        self.assertGreater(dense["act"], 8)
        self.assertLess(dense["act_shape"], 2.1)
        self.assertGreater(
            s["models"][records.MODELS[0]]["act_score"]["chi2"], records.LIMIT
        )
        self.assertLess(
            s["models"]["red/1e-29-d16"]["act_score"]["chi2"], records.LIMIT
        )
        self.assertEqual(
            s["models"]["red/1e-29-d16"]["boundary_displacements"], ["H0-1"]
        )

    def test_exact_period_information_at_one_unit_of_survey_noise(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.growth.resolution import (
            period_bounds,
        )

        bounds = period_bounds()
        for survey, limit in (("desi", F(4, 100)), ("act", F(24, 100))):
            quiet = bounds["high", 16, survey]
            self.assertLess(max(v[1] for pair, v in quiet.items() if 30 in pair), limit)
        dense = bounds["high", 1, "act"]
        self.assertTrue(all(v[0] > 2 for v in dense.values()))
        self.assertGreater(dense[31, 29][0] / 2, F(4186, 1000))

    def test_two_indistinguishable_skies_can_cost_more_than_one_clock_error(self):
        import json
        from pathlib import Path

        from cosmology.expansion_rate.acoustic.distances import squared_residual
        from cosmology.expansion_rate.acoustic.recombination.supplies.growth import (
            records,
        )

        folder = Path(records.__file__).parent
        trial = json.loads((folder / "clock-examples.json").read_text())
        archive = records.archive()["observations"]
        for run in (
            trial["red-giant electron"]["separated_clocks"],
            trial["red-giant electron"]["separated_clocks"]["refined"],
        ):
            first, second = run["pair"]
            self.assertEqual(
                {k: v for k, v in first["inputs"].items() if k != "H0"},
                {k: v for k, v in second["inputs"].items() if k != "H0"},
            )
            clocks = [r["clock_1e17_per_year"] for r in run["pair"]]
            self.assertGreater(min(clocks[0], -clocks[1]), 0)
            self.assertGreater((clocks[0] - clocks[1]) / 2, 4.52)
            for cell, drift in zip(run["pair"], clocks, strict=True):
                self.assertLess(abs(drift + 3.1), 1.96 * 3.4)
                self.assertLess(max(cell["act_chi2"], cell["desi_chi2"]), records.LIMIT)
            for instrument, cov, maximum in (
                ("act", "measurement_cov", 0.005),
                ("desi", "conditional_cov", 0.00083),
            ):
                delta = [
                    a - b
                    for a, b in zip(first[instrument], second[instrument], strict=True)
                ]
                self.assertLess(
                    squared_residual(delta, archive[instrument][cov]), maximum**2
                )

    def test_nonlinear_calibration_draws_keep_the_distance_scale_dependence(self):
        import json
        from pathlib import Path

        from cosmology.expansion_rate.acoustic.recombination.supplies.growth import (
            records,
        )

        trials = json.loads(
            Path(records.__file__).with_name("input-draws.json").read_text()
        )
        for model in ("fixed", "field"):
            for high, low in zip(
                trials["galaxy electron"][model],
                trials["red-giant electron"][model],
                strict=True,
            ):
                self.assertLess(high["act"]["tail"], 0.05)
                self.assertGreater(low["act"]["tail"], 0.05)
                self.assertGreater(min(high["desi"]["tail"], low["desi"]["tail"]), 0.05)
                if model == "field":
                    self.assertLess(0, low["zero_field"])
                    self.assertLess(low["zero_field"], low["draws"])
