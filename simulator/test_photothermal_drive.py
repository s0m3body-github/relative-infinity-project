import unittest
from fractions import Fraction as Q

from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive import (
    material,
)
from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal import (
    study,
)


class PhotothermalDrive(unittest.TestCase):
    def test_pulse_pair_reads_a_single_copy_of_the_folded_trace(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal import (
            emission,
        )

        r = emission.result()
        self.assertEqual(r["single_points"], 21)
        self.assertEqual(r["near_delays_fs"], [95, 105])
        self.assertEqual(r["far_delays_fs"], [255, 265, 275, 285, 295])
        self.assertGreater(r["observed_contrast"], Q(1, 10))
        self.assertLess(r["instant_family_upper"], r["within_window_span"][0])
        self.assertLess(r["instant_contrast"], r["instant_family_upper"])
        self.assertGreater(r["two_temperature_contrast"], Q(1, 10))
        self.assertLess(
            abs(r["observed_contrast"] - r["preprint_observed_contrast"]), Q(1, 10000)
        )
        self.assertTrue(
            Q("1e-10")
            < r["visible_emitted_fraction_range"][0]
            < r["visible_emitted_fraction_range"][1]
            < Q("2e-9")
        )

    def test_memoryless_bound_is_independent_of_quadrature(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.photothermal import (
            emission,
        )

        for delay in (90, 100, 110, 250):
            excess = emission.pair_integral(delay) / emission.pair_integral(500) - 1
            self.assertGreaterEqual(excess, 0)
            self.assertLessEqual(Q(excess), emission.overlap_cap(delay))
        self.assertLess(emission.overlap_cap(90), Q(4, 100))
        self.assertLess(
            Q(abs(emission.pair_integral(95, 96) - emission.pair_integral(95))),
            Q(1, 10**18),
        )

    def test_signed_emission_comparison_retains_unknown_sampling_error(self):
        from simulator.evidence import evaluate

        (case,) = evaluate(case="graphene-pulse-pair-emission")
        (p,) = case["comparison"]["points"]
        self.assertIsNone(p["observed_se"])
        self.assertIn("fitted", case["reference_calibration"])
        self.assertTrue(p["hajduch_minus_observed"] < 0)
        self.assertGreater(
            abs(p["hajduch_minus_observed"]), abs(p["standard_minus_observed"])
        )

    def test_published_yield_is_the_scored_observation(self):
        from simulator.evidence import evaluate

        (case,) = evaluate(case="graphene-photothermal-yield")
        (row,) = case["comparison"]["points"]
        self.assertEqual((row["observed"], row["observed_se"]), (89.6, 4.44))
        self.assertAlmostEqual(row["hajduch_minus_observed"], 10.4)
        self.assertAlmostEqual(row["standard_minus_observed"], 10.4)
        self.assertEqual(row["hajduch_minus_standard"], 0)
        self.assertEqual((case["status"], case["standard"]["status"]), ("GAP", "GAP"))

    def test_independent_port_and_heater_calibrations(self):
        d = study.audit()
        self.assertEqual(d["geometric_heater_share"], Q(25, 66))
        self.assertTrue(Q("0.83") < d["spectrum_absorptance"] < Q("0.84"))
        self.assertLess(d["spectrum_absorptance_bounds"][1], Q("0.8674"))
        self.assertTrue(
            all(Q(".34") < x < Q(".37") for x in d["plotted_heater_shares"])
        )
        self.assertTrue(Q("0.0035") < d["plotted_heater_slope_W_K"] < Q("0.0037"))
        self.assertGreater(
            d["geometric_heater_slope_W_K"], d["plotted_heater_slope_W_K"]
        )
        self.assertGreater(d["laser_rise_K"], 7)
        self.assertLess(d["laser_rise_K"], Q("7.6"))
        self.assertLess(
            d["transfers"]["printed"]["heat_yield"],
            d["transfers"]["spectrum_and_geometry"]["heat_yield"],
        )

    def test_signed_plateau_and_intercept_are_observable(self):
        audit = study.audit()
        transfers = audit["transfers"]
        affine = transfers["affine_in_calibrated_range"]
        slope = audit["geometric_heater_slope_W_K"]
        offset = audit["geometric_heater_intercept_W"]
        power = study.LASER_W * audit["spectrum_absorptance"]
        self.assertEqual(slope * affine["predicted_rise_K"] + offset, power)
        self.assertEqual(affine["heat_yield"] * power, slope * audit["laser_rise_K"] + offset)
        self.assertAlmostEqual(float(100 * affine["heat_yield"]), 89.443, places=3)
        for name, item in transfers.items():
            self.assertEqual(
                item["predicted_rise_K"] - item["measured_rise_K"], item["residual_K"]
            )
            fraction = item["measured_rise_K"] / item["predicted_rise_K"]
            if name in ("interpolated", "affine_in_calibrated_range"):
                self.assertNotEqual(item["heat_yield"], fraction)
                self.assertTrue(Q("0.89") < item["heat_yield"] < Q("0.90"))
            else:
                self.assertEqual(item["heat_yield"], fraction)
        self.assertNotEqual(
            transfers["spectrum_and_geometry"]["predicted_rise_K"],
            transfers["zero_intercept"]["predicted_rise_K"],
        )
        self.assertNotEqual(
            transfers["interpolated"]["predicted_rise_K"],
            transfers["spectrum_and_geometry"]["predicted_rise_K"],
        )

    def test_prompt_and_delayed_irreversible_escape(self):
        eta = Q("0.896")
        for pulse in (material.CONTROL, material.FORECAST):
            gate = material.WIDTH / 2
            deadline = Q(47, 72)
            for t in (0, gate, material.WIDTH, deadline, 1, 1 + material.WIDTH):
                now = study.reservoir(pulse, eta, 0, t)
                late = study.reservoir(pulse, eta, 1, t)
                self.assertEqual(now["heat"], late["heat"])
                for ledger in (now, late):
                    self.assertEqual(
                        ledger["stored"] + ledger["escaped"], ledger["deposited"]
                    )
                if 0 < t <= deadline:
                    self.assertEqual(
                        late["stored"] - now["stored"], (1 - eta) * now["deposited"]
                    )
                if t >= 1 + material.WIDTH:
                    self.assertEqual(now, late)
        with self.assertRaises(ValueError):
            study.reservoir(material.CONTROL, eta, -1, 0)
