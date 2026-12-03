import json
import unittest
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive import heat


class OutgoingGuardTest(unittest.TestCase):
    def setUp(self):
        self.path = {
            "total_fJ_max": 1,
            "early_fJ_min": "0.60",
            "early_background_fJ_max": "0.05",
            "late_to_early_max": "0.05",
        }
        self.guard = {"calibrated_gate_ps": [12, 13], "paths": {"side": self.path}}
        self.row = {
            "run": "synthetic interrupted later pulse",
            "pulse": "later",
            "elapsed_ps": "12.5",
            "timing_error_ps": "0.05",
            "deposit_full_fJ": ["23.38", "23.42"],
            "transmitted_full_fJ": [1000, 1000],
            "deposit_to_gate_fJ": ["3.09", "3.15"],
            "read_fJ": ["1.54", "1.58"],
            "post_in_fJ_max": "0.02",
            "inward_to_gate_fJ_max": "0.10",
            "outward_control": self.guard,
        }

    def test_equal_thermometer_and_total_collector_can_resolve_different_histories(
        self,
    ):
        out = heat.score(self.row, 100)
        early = Q(10, 19)
        self.assertEqual(out["outward_control"]["pre_out_fJ_min"], early)
        self.assertIsNone(out["outward_control"]["post_out_fJ_max"])
        low, high = out["gate_deficit_fraction"]
        self.assertEqual(low, (early - Q(".1")) / Q("23.42"))
        self.assertGreater(low, Q(".0182"))
        self.assertEqual(high, Q("1.63") / Q("23.38"))
        self.assertEqual(
            out["balance_stored_fraction"][1], (Q("3.25") - early) / Q("23.38")
        )
        self.assertEqual(out["earlier_deficit_fraction"][0], -Q(".1") / Q("23.38"))
        # Prompt spill and leakage from after the cut can explain this entire tag.
        self.path["early_fJ_min"] = "0.10"
        out = heat.score(self.row, 100)
        self.assertEqual(out["outward_control"]["pre_out_fJ_min"], 0)
        self.assertLessEqual(out["gate_deficit_fraction"][0], 0)
        self.assertEqual(out["stored_at_gate_fJ"], (Q("1.52"), None))

    def test_an_early_exit_needs_only_a_pre_cut_inward_budget_to_bound_net_loss(self):
        del self.row["post_in_fJ_max"]
        out = heat.score(self.row, 100)
        self.assertGreater(out["gate_deficit_fraction"][0], 0)
        self.assertIsNone(out["gate_deficit_fraction"][1])
        self.assertIsNone(out["stored_fraction"][0])
        self.row["inward_to_gate_fJ_max"] = 1
        self.assertLess(heat.score(self.row, 100)["gate_deficit_fraction"][0], 0)
        del self.row["inward_to_gate_fJ_max"]
        out = heat.score(self.row, 100)
        self.assertEqual(out["gate_deficit_fraction"], (None, None))
        self.assertEqual(out["outward_control"]["pre_out_fJ_min"], Q(10, 19))

    def test_partial_collector_sets_a_gate_bound_before_any_thermometer_reading(self):
        del self.row["read_fJ"]
        del self.row["post_in_fJ_max"]
        expected_loss = Q(10, 19) - Q(".10")
        for use_return_monitor in (False, True):
            if use_return_monitor:
                del self.row["inward_to_gate_fJ_max"]
                self.row["read_control"] = {
                    "read_ps": [95, 100],
                    "monitored_through_ps": 100,
                    "post_drive_fJ_max": 0,
                    "other_inward_fJ_max": ".10",
                    "paths": {},
                }
            with self.subTest(use_return_monitor=use_return_monitor):
                out = heat.score(self.row, 100)
                self.assertEqual(out["stored_at_gate_fJ"], (None, None))
                self.assertEqual(
                    out["gate_deficit_fraction"], (expected_loss / Q("23.42"), None)
                )
                self.assertEqual(
                    out["balance_stored_fraction"],
                    (None, (Q("3.15") - expected_loss) / Q("23.38")),
                )
                self.assertTrue(out["gate_balance_consistent"])
                self.assertFalse(out["covers_retention_deadline"])

        del self.row["outward_control"]
        with self.assertRaises(ValueError):
            heat.score(self.row, 100)

    def test_post_cut_cap_needs_all_paths_and_coverage_through_the_read(self):
        self.row["read_ps"] = [90, 100]
        self.guard.update(covered_through_ps=100, post_other_fJ_max="0.03")
        # A blind or incompletely sampled outgoing channel leaves the late cap open.
        self.path["post_collection_min"] = 0
        self.assertIsNone(
            heat.score(self.row, 100)["outward_control"]["post_out_fJ_max"]
        )
        self.path["post_collection_min"] = "0.75"
        post = (1 - Q(10, 19)) / Q(".75") + Q(".03")
        out = heat.score(self.row, 100)
        self.assertEqual(out["outward_control"]["post_out_fJ_max"], post)
        self.assertEqual(out["stored_at_gate_fJ"][1], Q("1.58") + post)
        # This second bound on the gate deficit also works with unknown earlier returns.
        del self.row["inward_to_gate_fJ_max"]
        self.assertEqual(
            heat.score(self.row, 100)["gate_deficit_fraction"][0],
            (Q("3.09") - Q("1.58") - post) / Q("23.42"),
        )
        self.guard["covered_through_ps"] = "99.99"
        self.assertIsNone(
            heat.score(self.row, 100)["outward_control"]["post_out_fJ_max"]
        )
        self.guard["covered_through_ps"] = 100
        del self.guard["post_other_fJ_max"]
        self.assertIsNone(
            heat.score(self.row, 100)["outward_control"]["post_out_fJ_max"]
        )

    def test_enclosure_and_attainability_for_finite_port_energies(self):
        for pre, late, through_pre, leak, background in product(
            (0, 1, 4), (0, 2, 5), (0, Q(1, 2), 1), (0, Q(1, 4), 1), (0, 1)
        ):
            total = pre + late
            tag = through_pre * pre + leak * late + background
            path = dict(
                self.path,
                total_fJ_max=total,
                early_fJ_min=tag,
                early_background_fJ_max=background,
                late_to_early_max=leak,
                post_collection_min=1,
            )
            a, z = heat.guard_channel(path)
            self.assertLessEqual(a, pre)
            self.assertGreaterEqual(z, late)
            # At the adverse endpoints the pre and post limits are simultaneously sharp.
            if through_pre == 1 and leak < 1:
                self.assertEqual((a, z), (pre, late))

    def test_disjoint_channels_share_one_readout_and_one_inward_allowance(self):
        second = dict(
            self.path,
            total_fJ_max=".5",
            early_fJ_min=".5",
            early_background_fJ_max=0,
            late_to_early_max=0,
            post_collection_min=1,
        )
        self.guard["paths"]["second port"] = second
        self.path["post_collection_min"] = 1
        self.guard.update(covered_through_ps=100, post_other_fJ_max=".1")
        self.row["read_control"] = {
            "read_ps": [95, 100],
            "monitored_through_ps": 100,
            "post_drive_fJ_max": 0,
            "other_inward_fJ_max": ".1",
            "paths": {},
        }
        out = heat.score(self.row, 100)
        self.assertEqual(out["outward_control"]["pre_out_fJ_min"], Q(10, 19) + Q(".5"))
        self.assertEqual(
            out["outward_control"]["post_out_fJ_max"], 1 - Q(10, 19) + Q(".1")
        )
        self.assertTrue(out["gate_balance_consistent"])
        del self.row["read_control"]
        self.row["read_ps"] = [5, 6]
        del self.guard["post_other_fJ_max"]
        with self.assertRaises(ValueError):
            heat.score(self.row, 100)

    def test_timing_background_and_impossible_budgets(self):
        self.guard["calibrated_gate_ps"] = ["12.46", 13]
        with self.assertRaises(ValueError):
            heat.score(self.row, 100)
        self.guard["calibrated_gate_ps"] = [12, 13]
        for update in (
            {"early_fJ_min": "1.06"},
            {"late_to_early_max": "1.01"},
            {"total_fJ_max": -1},
            {"post_collection_min": 2},
        ):
            with self.subTest(update=update), self.assertRaises(ValueError):
                heat.guard_channel(dict(self.path, **update))
        self.row["read_fJ"] = ["3.1", "3.11"]
        out = heat.score(self.row, 100)
        self.assertFalse(out["gate_balance_consistent"])
        self.assertIsNone(out["gate_deficit_fraction"])
        self.assertIsNone(out["earlier_deficit_fraction"])
        self.assertEqual(out["outward_control"]["pre_out_fJ_min"], Q(10, 19))

    def test_replayable_guard_example_and_published_calorimeter(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard import (
            west,
        )

        inputs = json.loads(Path(west.__file__).with_name("example.json").read_text())
        out = heat.score(inputs["records"][0], inputs["empty_arm_ps"])
        self.assertGreater(out["gate_deficit_fraction"][0], Q(".0182"))
        upper_stored = out["balance_stored_fraction"][1]
        lower_forecast = out["forecast_fraction"][0] - out["fraction_recoil_allowance"]
        self.assertLess(upper_stored, Q(".11650"))
        self.assertGreater(lower_forecast - upper_stored, Q(".01383"))
        measured = west.report()
        self.assertEqual(measured["four_run_mean_percent"], Q(".1325"))
        self.assertTrue(Q("1.010") < measured["corrected_ratio"] < Q("1.012"))
        self.assertTrue(Q("1.294") < measured["raw_laser_ratio"] < Q("1.297"))
        lo, hi = measured["cooling_prediction"]
        self.assertLess(hi - lo, Q(1, 10**10))
        self.assertTrue(Q("1.0109") < lo <= hi < Q("1.0111"))
        self.assertLess(measured["plot_reading_interval"][0], lo)
        self.assertGreater(measured["plot_reading_interval"][1], hi)

    def test_pre_cut_shape_bounds_even_an_unknown_cooling_rate(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard import (
            west,
        )

        shape = west.report()["concavity"]
        self.assertEqual(shape["marker_pair_s"], (8, 20))
        self.assertEqual(shape["marker_allowance_required_px"], Q(69, 28))
        self.assertEqual(shape["observed_ratio_upper"], Q(59, 154))
        self.assertEqual(shape["concave_ratio_lower"], Q(2, 5))
        self.assertEqual(shape["delay_pair_s"], (8, 12))
        self.assertEqual(shape["common_onset_delay_required_s"], Q(18, 17))

    def test_published_guard_keeps_the_earlier_misses_and_one_shared_anchor(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard import (
            west,
        )

        case = west.measurement()
        self.assertEqual((case["status"], case["standard"]["status"]), ("GAP", "GAP"))
        points = case["comparison"]["points"]
        self.assertEqual(len(points), 6)
        self.assertTrue(all(p["observed_se"] is None for p in points))
        self.assertTrue(
            points[-1]["hajduch_minus_observed"]
            < 0
            < points[-1]["standard_minus_observed"]
        )
        for trace in case["trace_diagnostics"].values():
            self.assertEqual(trace["individually_outside_at_s"], [8, 20])
            self.assertEqual(trace["most_conflicting_times_s"], [8, 20])
        for metrics in (case["metrics"], case["standard"]["metrics"]):
            self.assertTrue(3.7 < metrics["minimum_common_marker_allowance_px"] < 3.8)


if __name__ == "__main__":
    unittest.main()
