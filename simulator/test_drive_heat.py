import json
import unittest
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive import heat


class DriveHeatTest(unittest.TestCase):
    def setUp(self):
        # Arithmetic controls in fJ. These are not observations.
        self.row = {
            "run": "left sheet, example",
            "pulse": "symmetric",
            "elapsed_ps": "25/2",
            "timing_error_ps": 0,
            "transmitted_full_fJ": [4200, 4200],
            "deposit_full_fJ": [99, 101],
            "deposit_to_gate_fJ": [49, 51],
            "read_fJ": [44, 45],
            "post_in_fJ_max": 1,
            "post_out_fJ_max": 2,
        }

    def test_midpoints_and_times_from_first_contact(self):
        targets = heat.design()
        self.assertEqual(targets["midpoint_ps"], targets["empty_arm_ps"] / 8)
        self.assertEqual(targets["deadline_ps"], targets["empty_arm_ps"] * Q(47, 72))
        self.assertEqual(targets["symmetric"]["midpoint_fraction"], Q(1, 2))
        self.assertEqual(targets["later"]["midpoint_fraction"], Q(1093, 8192))
        self.assertTrue(Q("18.19") < targets["old_request_over_supply"] < Q("18.20"))
        for pulse in ("symmetric", "later"):
            lo, hi = targets[pulse]["fraction_at_midpoint_with_timing_error"]
            f = targets[pulse]["midpoint_fraction"]
            self.assertLess(lo, f)
            self.assertLess(f, hi)
            self.assertLess(max(f - lo, hi - f), Q(1, 100))

    def test_slow_read_and_independent_optical_denominator(self):
        row = heat.score(self.row, 100)
        self.assertEqual(row["stored_at_gate_fJ"], (43, 47))
        self.assertEqual(row["stored_fraction"], (Q(43, 101), Q(47, 99)))
        self.assertEqual(row["deposit_minus_stored_fJ"], (2, 8))
        self.assertEqual(row["deposit_minus_stored_fraction"], (Q(2, 101), Q(8, 99)))
        self.assertEqual(
            row["shape_minus_optical_fraction"],
            (Q(1, 2) - Q(51, 99), Q(1, 2) - Q(49, 101)),
        )
        self.assertGreater(row["forecast_minus_stored_fraction"][0], 0)
        self.assertNotIn("earlier_deficit_fraction", row)

    def test_catch_up_after_an_early_escape_requires_a_return_budget(self):
        # Both histories have the same drive optics and the same terminal calorimeter.
        # In the second one, half the midpoint deposit leaves and comes back.
        mid = Q(1093, 8192)
        row = dict(
            self.row,
            pulse="later",
            elapsed_ps=66,
            deposit_full_fJ=[1, 1],
            deposit_to_gate_fJ=[1, 1],
            read_fJ=[1, 1],
            post_in_fJ_max=0,
            post_out_fJ_max=0,
            inward_to_gate_fJ_max=0,
        )
        self.assertEqual(heat.score(row, 100)["earlier_deficit_fraction"], (0, 0))
        row["inward_to_gate_fJ_max"] = mid / 2
        out = heat.score(row, 100)
        self.assertEqual(out["earlier_deficit_fraction"], (-mid / 2, mid / 2))
        self.assertTrue(out["covers_retention_deadline"])
        row["timing_error_ps"] = 1
        self.assertFalse(heat.score(row, 100)["covers_retention_deadline"])

    def test_self_normalizing_hides_constant_escape_for_both_pulses(self):
        for label, deposit in (("symmetric", Q(1, 2)), ("later", Q(1093, 8192))):
            # Losing half as it enters gives the expected ratio on a heat-only meter.
            stored = deposit / 2
            self.assertEqual(stored / Q(1, 2), deposit)
            row = dict(
                self.row,
                pulse=label,
                deposit_full_fJ=[1, 1],
                deposit_to_gate_fJ=[deposit, deposit],
                read_fJ=[stored, stored],
                post_in_fJ_max=0,
                post_out_fJ_max=0,
            )
            out = heat.score(row, 100)
            self.assertEqual(out["shape_minus_optical_fraction"], (0, 0))
            self.assertEqual(out["forecast_minus_stored_fraction"], (stored, stored))

    def test_terminal_bound_encloses_each_earlier_exchange(self):
        row = dict(
            self.row,
            elapsed_ps=66,
            deposit_full_fJ=[12, 12],
            deposit_to_gate_fJ=[12, 12],
            post_in_fJ_max=0,
            post_out_fJ_max=0,
        )
        for in1, out1, in2, out2 in product((0, 1, 3), repeat=4):
            final = 12 + in1 + in2 - out1 - out2
            row.update(read_fJ=[final, final], inward_to_gate_fJ_max=in1 + in2)
            low, high = heat.score(row, 100)["earlier_deficit_fraction"]
            for deficit in (0, out1 - in1, 12 - final):
                self.assertLessEqual(low, Q(deficit, 12))
                self.assertLessEqual(Q(deficit, 12), high)

    def test_wrong_optics_or_excess_energy_stays_visible(self):
        row = dict(self.row, read_fJ=[70, 71], inward_to_gate_fJ_max=0)
        out = heat.score(row, 100)
        self.assertLess(out["deposit_minus_stored_fJ"][1], 0)
        self.assertIsNone(out["earlier_deficit_fraction"])
        self.assertFalse(out["covers_retention_deadline"])
        # A mis-shaped passive pulse can close its heat budget exactly.
        row.update(
            read_fJ=[40, 40],
            deposit_to_gate_fJ=[40, 40],
            post_in_fJ_max=0,
            post_out_fJ_max=0,
        )
        out = heat.score(row, 100)
        self.assertEqual(out["deposit_minus_stored_fJ"], (0, 0))
        self.assertGreater(out["shape_minus_optical_fraction"][0], 0)

    def test_signed_observations_and_invalid_bounds(self):
        row = dict(self.row, read_fJ=[-1, 1], post_in_fJ_max=0, post_out_fJ_max=0)
        self.assertEqual(heat.score(row, 100)["stored_fraction"], (-Q(1, 99), Q(1, 99)))
        for change in (
            {"deposit_full_fJ": [0, 1]},
            {"transmitted_full_fJ": [0, 1]},
            {"read_fJ": [1, 0]},
            {"read_fJ": "12"},
            {"timing_error_ps": -1},
            {"post_out_fJ_max": -1},
            {"inward_to_gate_fJ_max": -1},
            {"pulse": "unknown"},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                heat.score(dict(self.row, **change), 100)

    def test_complete_retention_can_coexist_with_wrong_absolute_absorptance(self):
        row = dict(
            self.row,
            transmitted_full_fJ=[1000, 1000],
            deposit_full_fJ=[12, 12],
            deposit_to_gate_fJ=[6, 6],
            read_fJ=[6, 6],
            post_in_fJ_max=0,
            post_out_fJ_max=0,
        )
        out = heat.score(row, 100)
        self.assertEqual(out["forecast_minus_stored_fraction"], (0, 0))
        lo, hi = out["port_forecast_minus_full_deposit_fJ"]
        self.assertGreater(lo, 9)
        self.assertGreater(hi, lo)

    def test_round_trips_from_the_sheet_in_the_frozen_geometry(self):
        target = heat.design()
        arm = target["empty_arm_ps"]
        end = target["first_end_return_ps"]
        centre = target["first_centre_return_ps"]
        self.assertEqual(end, Q(71, 396) * arm)
        self.assertEqual(centre, Q(40, 99) * arm)
        self.assertLess(target["midpoint_ps"], end)
        self.assertLess(end, centre)
        self.assertLess(centre, target["deadline_ps"])
        self.assertEqual(target["deadline_round_trip_clearance_mm"], Q(235, 24))

    def test_single_return_budget_for_a_delayed_meter(self):
        sample = Path(heat.__file__).with_name("heat-control-example.json")
        inputs = json.loads(sample.read_text(), parse_float=str)
        row = inputs["records"][0]
        result = heat.score(row, inputs["empty_arm_ps"])
        self.assertEqual(
            result["read_control"]["path_caps_fJ"],
            {"end": Q(".09"), "centre": Q(".01")},
        )
        self.assertEqual(
            result["read_control"]["inward_through_read_fJ_max"], Q(".125")
        )
        self.assertEqual(result["stored_at_gate_fJ"], (Q("23.19"), None))
        self.assertEqual(
            result["balance_stored_fraction"],
            (Q("23.19") / Q("23.42"), Q("23.545") / Q("23.38")),
        )
        self.assertIsNone(result["deposit_minus_stored_fraction"][0])
        self.assertIsNone(result["forecast_minus_stored_fraction"][0])
        self.assertTrue(result["covers_retention_deadline"])
        self.assertEqual(
            result["earlier_deficit_fraction"],
            (-Q(".125") / Q("23.38"), Q(".23") / Q("23.38")),
        )
        self.assertLess(result["earlier_deficit_fraction"][1], Q(1, 100))

    def test_midpoint_cut_with_a_slow_read_has_two_indistinguishable_losses(self):
        for label in heat.PULSES:
            fraction = heat.fraction_window(heat.PULSES[label], "12.5", 0, 100)[0]
            row = dict(
                self.row,
                pulse=label,
                deposit_full_fJ=[100, 100],
                deposit_to_gate_fJ=[100 * fraction] * 2,
                read_fJ=[50 * fraction] * 2,
                post_in_fJ_max=0,
            )
            del row["post_out_fJ_max"]
            # Half the prefix left before the cut, or the same energy left after it.
            low, high = heat.score(row, 100)["deposit_minus_stored_fraction"]
            self.assertIsNone(low)
            self.assertEqual(high, fraction / 2)
            # An independent cap on late escape can identify which history is possible.
            row["post_out_fJ_max"] = 0
            self.assertEqual(
                heat.score(row, 100)["deposit_minus_stored_fraction"],
                (fraction / 2, fraction / 2),
            )

    def test_returns_after_the_cut_and_coincident_with_readout(self):
        control = {
            "read_ps": [18, 19],
            "monitored_through_ps": 19,
            "post_drive_fJ_max": 1,
            "other_inward_fJ_max": 2,
            "paths": {
                "end": {
                    "earliest_ps": 19,
                    "registered_fJ_max": 3,
                    "collection_min": "3/4",
                },
                "centre": {"earliest_ps": 40},
            },
        }
        row = dict(self.row, read_control=control)
        del row["post_in_fJ_max"]
        result = heat.score(row, 100)
        self.assertEqual(
            result["read_control"]["path_caps_fJ"], {"end": 4, "centre": 0}
        )
        self.assertEqual(result["read_control"]["inward_through_gate_fJ_max"], 2)
        self.assertEqual(result["read_control"]["inward_through_read_fJ_max"], 6)
        self.assertEqual(result["stored_at_gate_fJ"], (37, 47))
        # A separate, tighter post-cut monitor can improve the result.
        row["post_in_fJ_max"] = 1
        self.assertEqual(heat.score(row, 100)["earlier_deficit_fraction"][1], Q(10, 99))
        for update in (
            {"read_ps": [12, 19]},
            {"monitored_through_ps": "18.99"},
            {"other_inward_fJ_max": -1},
            {"post_drive_fJ_max": -1},
            {
                "paths": {
                    "open": {
                        "earliest_ps": 0,
                        "registered_fJ_max": 0,
                        "collection_min": 0,
                    }
                }
            },
        ):
            with self.subTest(update=update), self.assertRaises(ValueError):
                heat.score(dict(row, read_control=dict(control, **update)), 100)
        # The central path needs a measurement once the meter reads late enough.
        with self.assertRaises(ValueError):
            heat.score(
                dict(
                    row,
                    read_control=dict(
                        control, read_ps=[40, 41], monitored_through_ps=41
                    ),
                ),
                100,
            )

    def test_window_bound_includes_all_histories_with_a_single_shared_inflow(self):
        row = dict(
            self.row,
            elapsed_ps=66,
            deposit_full_fJ=[100, 100],
            deposit_to_gate_fJ=[100, 100],
        )
        del row["post_in_fJ_max"], row["post_out_fJ_max"]
        for i1, i2, i3, o1, o2, o3 in product((0, 5), repeat=6):
            # Before midpoint, midpoint to late gate, gate to readout.
            added = i1 + i2 + i3
            final = 100 + 2 + added - o1 - o2 - o3
            control = {
                "read_ps": [80, 81],
                "monitored_through_ps": 81,
                "post_drive_fJ_max": 2,
                "other_inward_fJ_max": added,
                "paths": {},
            }
            result = heat.score(
                dict(row, read_fJ=[final, final], read_control=control), 100
            )
            low, high = result["earlier_deficit_fraction"]
            self.assertEqual(high, Q(o1 + o2 + o3, 100))
            for deficit in (0, o1 - i1, o1 + o2 - i1 - i2):
                self.assertLessEqual(low, Q(deficit, 100))
                self.assertLessEqual(Q(deficit, 100), high)
        # A reading higher than drive plus the measured return is inconsistent.
        control.update(post_drive_fJ_max=0, other_inward_fJ_max=3)
        result = heat.score(dict(row, read_fJ=[104, 104], read_control=control), 100)
        self.assertIsNone(result["earlier_deficit_fraction"])
        self.assertIsNone(result["balance_stored_fraction"])
        self.assertFalse(result["covers_retention_deadline"])


if __name__ == "__main__":
    unittest.main()
