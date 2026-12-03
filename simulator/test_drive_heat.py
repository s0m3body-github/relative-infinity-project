import unittest
from fractions import Fraction as Q
from itertools import product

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


if __name__ == "__main__":
    unittest.main()
