"""Finite gravity-source restrictions and independent composition readouts."""

import unittest
from fractions import Fraction as F


class MaterialUniversality(unittest.TestCase):
    def test_two_material_arrivals_and_light_on_one_receiver_clock(self):
        from gravity.material_universality.proper_time import flight

        r = flight()
        self.assertEqual(r["signed_local_speeds"], (-F(5, 13), -F(3, 5)))
        self.assertEqual(r["flight_times"], (F(49, 100), F(49, 100)))
        self.assertEqual(r["light_time"], F(7, 30))
        self.assertEqual(r["receiver_delays"], (F(77, 300), F(77, 300)))
        self.assertEqual(r["onboard_proper_time"], F(7, 15))
        self.assertEqual(r["crossing_time_variation"], 0)
        self.assertLess(r["proper_time_second_variation"], 0)

    def test_isolated_material_line_has_one_symmetric_monopole(self):
        from gravity.material_universality.exchange import line_certificate

        for momentum in [
            (2, 0, 0, 0),
            (5, 3, 0, 0),
            (1, 0, 0, 1),
            (F(7, 3), 1, -F(2, 3), 0),
        ]:
            check = line_certificate(momentum)
            self.assertEqual(check["constraint_rank"], 9)
            self.assertEqual(check["free_components"], 1)
            self.assertEqual(check["pure_line_residual"], 0)
            self.assertGreater(check["trace_load_residual"], 0)

    def test_scattering_requires_equal_active_weights(self):
        from gravity.material_universality.exchange import junctions

        r = junctions()
        self.assertEqual(r["constraint_rank"], 2)
        self.assertEqual(r["universal_residual"], 0)
        self.assertEqual(r["shifted_residual"], (F(1, 60), F(1, 20), -F(1, 30), 0))
        self.assertEqual(r["shifted_vertex_work"], -F(1, 20))
        self.assertEqual(r["subdivided_vertex_work"], r["shifted_vertex_work"])
        self.assertEqual(r["one_contact_rank"], 1)
        self.assertEqual(r["forward_rank"], 0)

    def test_gap_blind_dynamical_scalar(self):
        from gravity.material_universality.scalar import chain

        r = chain()
        self.assertEqual(r["initial_field"], (0, -F(33, 80), -F(31, 40), -F(51, 80), 0))
        self.assertEqual(r["extra_accelerations"], (F(33, 1600), 0, -F(11, 400)))
        self.assertEqual(r["energy_drift"], 0)
        self.assertGreater(r["field_change"], 0)
        self.assertGreater(r["source_displacement"], 0)
        self.assertEqual(r["proper_gap_change"], 0)
        self.assertEqual(r["first_signal_tick"], 3)

    def test_passive_weights_from_closed_work(self):
        from gravity.material_universality.exchange import closed_work

        self.assertEqual(closed_work((1, 1), (1, 1)), 0)
        self.assertEqual(closed_work((1, 1), (F(21, 20), 1)), F(1, 600))
        self.assertEqual(closed_work((2, 3), (4, 6)), 0)

    def test_pure_clock_increment_and_physical_rate(self):
        from gravity.material_universality.controller import reference_changes

        r = reference_changes()
        self.assertEqual(r["path_difference"], 0)
        self.assertEqual(r["time_relabel_action_error"], 0)
        self.assertEqual(r["clock_relabel_action_error"], 0)
        self.assertEqual(r["uniform_tick_equation_residual"], 0)
        self.assertEqual(r["local_gap_difference"], 0)
        self.assertEqual(r["inverse_rate_at_upper_site"], F(101, 100))
        self.assertGreater(r["relative_mode_frequency_squared"], 0)

    def test_closed_clock_reservoir_after_moving_a_body(self):
        from gravity.material_universality.controller import lift

        for size in (4, 16):
            ordinary = lift(size, 0)
            self.assertEqual(ordinary["work_ratio"], 1)
            shifted = lift(size, F(1, 10))
            self.assertGreater(shifted["work_ratio"], 1 + F(1, 40) * (1 + F(100, 101)))
            self.assertLess(shifted["work_ratio"], F(21, 20))
            self.assertGreater(shifted["final_rate"], 1)
            self.assertGreater(shifted["convexity_bound"], 0)
        smaller = lift(4, F(1, 10))["work_ratio"]
        larger = lift(16, F(1, 10))["work_ratio"]
        self.assertEqual(smaller, F(431523, 411070))
        self.assertGreater(smaller, larger)

    def test_charge_update_sign_and_independent_transfer(self):
        from gravity.material_universality.records import transfer

        r = transfer()
        self.assertEqual(r["calibration"], ["Ti-Pt", "Be-Ti"])
        self.assertGreater(r["design_determinant"], 0)
        self.assertGreater(r["rb_prediction_se"], 0)
        self.assertLess(r["rb_prediction_se"], 0.06)
        self.assertAlmostEqual(r["observed_rb"], 1.6)
        self.assertAlmostEqual(r["rb_tabulated_shift"], -4.4)
        self.assertGreater(abs(r["correlation"]), 0.8)
        self.assertAlmostEqual(
            sum(
                a * b for a, b in zip(r["calibration_coefficients"], r["training_eta"])
            ),
            r["rb_prediction"],
        )

    def test_measured_cases(self):
        from simulator.evidence import evaluate

        for name, value in (
            ("be-ti-material-fall", 0.3),
            ("rb-isotope-material-fall", 1.6),
        ):
            (r,) = evaluate(case=name)
            self.assertEqual(r["status"], "PASS")
            (point,) = r["comparison"]["points"]
            self.assertEqual(point["hajduch"], 0)
            self.assertEqual(point["hajduch_minus_standard"], 0)
            self.assertAlmostEqual(point["hajduch_minus_observed"], -value)

    def test_pendulum_reversal_retains_the_apparatus_offset(self):
        from gravity.material_universality.records import reversal

        fits = reversal()
        for axis, obs in (("north", 0.6), ("west", -2.5)):
            self.assertLess(abs(fits[axis]["be_minus_ti"] - obs), 0.12)
            self.assertEqual(fits[axis]["counts"], [4, 2])
            self.assertGreater(fits[axis]["reversal_stat_se"], 2)
        self.assertGreater(fits["west"]["frame_offset"], 8)

    def test_a_recoil_measurement_identifies_a_scalar_mass_offset(self):
        from gravity.material_universality.recoil import diagnose

        r = diagnose()
        self.assertEqual(r["initial_recoil"], F(1, 2))
        self.assertLess(r["upper_recoil"], r["initial_recoil"])
        self.assertEqual(r["recoil_inferred_lift"], r["static_scalar_lift"])
        self.assertEqual(r["scalar_recoil_slope"], -F(1, 20))
        self.assertEqual(r["scalar_release_excess"], -r["scalar_recoil_slope"])
        self.assertEqual(r["reference_recoil_change"], 0)

    def test_a_clock_one_form_survives_recoil_and_closes_the_clock_budget(self):
        from gravity.material_universality.recoil import one_form

        r = one_form()
        self.assertEqual(r["equal_local_recoil_difference"], 0)
        self.assertEqual(r["equal_local_gap_difference"], 0)
        self.assertEqual(r["closed_lift_ratio"], F(21, 20))
        self.assertEqual(r["closed_clock_rate_change"], 0)
        self.assertEqual(r["loop_clock_work"], F(3, 4000))
        self.assertEqual(r["time_relabel_error"], 0)
        self.assertEqual(r["scalar_clock_relabel_error"], 0)

    def test_proper_time_update_and_two_causal_routes(self):
        from gravity.material_universality.proper_time import clock_paths

        r = clock_paths()
        self.assertEqual(r["unit_norms"], [1, 1])
        self.assertEqual(r["clock_update_errors"], [0, 0])
        self.assertEqual(r["maximizing_choices"], [1, 1])
        self.assertGreater(min(r["next_path_deficits"]), 0)
        self.assertEqual(r["proper_clock_mass_change"], 0)
        self.assertEqual(r["proper_clock_loop"], 0)
        self.assertEqual(r["stationary_clock_loop"], F(3, 260))
        self.assertEqual(r["edge_reconstruction_error"], 0)
        self.assertEqual(
            r["edge_reconstruction_error_stationary"], abs(r["stationary_clock_loop"])
        )

    def test_clock_precision_without_a_matching_incoming_direction(self):
        from gravity.material_universality.proper_time import direction_certificate

        coarse = direction_certificate(F(1, 100))
        fine = direction_certificate(F(1, 10000))
        for r in (coarse, fine):
            self.assertGreater(r["one_unit_deficit"], 0)
            self.assertLessEqual(r["one_unit_deficit"], r["one_unit_bound"])
            self.assertLessEqual(r["one_unit_bound"], r["tolerance"])
            self.assertEqual(r["eight_step_deficit"], r["thirty_two_step_deficit"])
            self.assertEqual(r["one_unit_deficit"], r["eight_step_deficit"])
        self.assertGreater(fine["directions"], coarse["directions"])
        self.assertLess(fine["one_unit_bound"], coarse["one_unit_bound"])
        self.assertEqual(fine["one_unit_deficit"], coarse["one_unit_deficit"])
        self.assertLess(
            direction_certificate(F(1, 10**6))["one_unit_deficit"],
            fine["one_unit_deficit"],
        )
