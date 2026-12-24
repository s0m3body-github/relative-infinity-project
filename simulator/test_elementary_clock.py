"""Microscopic light links, material phases and two published readouts."""

import unittest
from fractions import Fraction as F


class ElementaryClock(unittest.TestCase):
    def test_native_clock_advances_only_on_the_light_links(self):
        from gravity.material_universality.exchange_clock.stream import stream_check

        r = stream_check()
        self.assertEqual(r["fourier_recurrence_errors"], [0, 0])
        self.assertEqual(r["massive_norm"], 1)
        self.assertEqual(r["reversal_error"], 0)
        self.assertEqual(r["outside_two_tick_light_cone"], 0)
        self.assertEqual(r["massless_first_arrivals"], [2, 6])
        self.assertGreater(r["massive_return_probability"], 0)

    def test_complete_composite_spectrum_selects_variable_contacts(self):
        from gravity.material_universality.exchange_clock.spectrum import (
            composite_control,
            weights_from_gaps,
        )

        r = composite_control()
        self.assertEqual(r["weak_commutator_error"], 0)
        self.assertEqual(r["mixture_slope"], 1)
        self.assertTrue(all(v > 0 for v in r["mixture_excess_in_squared_rate"]))
        self.assertEqual(r["recovered_mixture"], [F(1, 2), 0, F(1, 2)])
        self.assertEqual(r["single_endpoint_weights"], [0, 1, 0])
        self.assertEqual(r["hidden_weights"], r["hidden_expected_weights"])
        self.assertEqual(r["gap_trace_error"], 0)
        with self.assertRaises(ValueError):
            weights_from_gaps([F(1, 2)] * 2, [F(1, 2)] * 2)

    def test_micro_contact_and_change_of_open_ports(self):
        from gravity.material_universality.exchange_clock.ports import port_test

        r = port_test()
        self.assertEqual(r["clock_ratio"], F(13, 15))
        self.assertEqual(r["dark_load"], 0)
        self.assertEqual(r["bare_transmission"], F(169, 225))
        self.assertEqual(r["matched_transmission"], 1)
        self.assertEqual(r["round_trip_error"], 0)
        self.assertEqual(r["double_gated_ratio"], F(169, 225))

    def test_finite_moving_clock_identity(self):
        from gravity.material_universality.exchange_clock.carrier import finite_clock

        for turn, space in ((F(1, 10), F(1, 12)), (F(1, 16), F(1, 4)), (F(1, 20), 0)):
            r = finite_clock(turn, space)
            self.assertEqual(r["velocity_identity"], 0)
            self.assertEqual(r["clock_identity"], 0)
            self.assertGreater(r["proper_rate_squared"], 0)
            if space == F(1, 4):
                self.assertEqual(r["mass_clock_squared"], 0)
        self.assertEqual(finite_clock(F(1, 20), 0)["mass_clock_squared"], 1)

    def test_dispersion_bound_and_release(self):
        from gravity.material_universality.exchange_clock.carrier import (
            dispersion_certificate,
            interface,
        )

        r = dispersion_certificate(F(1, 10**5))
        self.assertLessEqual(r["total_phase_bound"], F(1, 10**5))
        self.assertGreater(r["steps"], 1)
        r = interface()
        self.assertEqual(r["clock_ratio"], F(13, 15))
        self.assertEqual(r["delays"], [F(77, 300)] * 2)
        self.assertEqual(r["clock_history"], F(7, 15))
        self.assertGreater(r["reflected_flux"], 0)
        self.assertEqual(r["total_flux"], 1)

    def test_hidden_real_exchanges_close_and_sense_a_path(self):
        from gravity.material_universality.exchange_clock.hidden import witness

        r = witness()
        self.assertEqual(r["bipartite_violation"], 0)
        self.assertEqual(r["diagonal_elements"], 0)
        self.assertEqual(r["projected_errors"], [0, 0])
        self.assertEqual(r["reference_offsets"], [0, 0])
        self.assertEqual(r["release_factors"], [F(21, 20), F(19, 20)])
        self.assertEqual(r["symmetry_partner_overlap"], 0)
        self.assertEqual(r["mixture_visibility_squared"], 0)
        self.assertEqual(r["twice_hold_visibility_squared"], 1)
        self.assertEqual(r["twice_hold_signed_fringe"], -1)

    def test_autonomous_source_and_hidden_sector(self):
        from gravity.material_universality.exchange_clock.hidden import closed_pair

        r = closed_pair()
        self.assertEqual(r["translation_error"], 0)
        self.assertEqual(r["hamiltonian_asymmetry"], 0)
        self.assertLess(r["energy_error_bound"], F(1, 10**18))
        self.assertEqual(r["current_projection_error"], 0)
        self.assertGreater(r["source_motion"], 0)
        self.assertGreater(r["source_current_rate_contrast"], 0)
        self.assertEqual(r["sector_leakage"], 0)

    def test_rubidium_cadence_uses_inertial_masses(self):
        from gravity.material_universality.exchange_clock.cadence import limit

        r = limit()
        lo, hi = r["dimensionless_threshold"]
        self.assertLess(0, lo)
        self.assertLess(lo, hi)
        self.assertLess(hi - lo, F(1, 10**15))
        self.assertLess(r["eta_at_low"][1], r["eta_upper"])
        self.assertGreater(r["eta_at_high"][0], r["eta_upper"])
        self.assertTrue(1e-32 < r["cadence_seconds"] < 1e-30)

    def test_held_atom_records_and_common_error(self):
        from gravity.material_universality.exchange_clock.records import held_atom

        r = held_atom()
        (point,) = r["comparison"]["points"]
        self.assertEqual(r["blocks"]["n"], 553)
        self.assertEqual(r["histogram_total"], r["blocks"]["n"])
        self.assertEqual(r["blocks"]["distinct_rows"], 553)
        for g in r["separation_groups"]:
            self.assertTrue(0.0007 < g["hold_phase_rad"] < 0.0017)
            self.assertAlmostEqual(g["hajduch"], 35.2, places=9)
        self.assertAlmostEqual(r["blocks"]["weighted_mean"], 33.0962, places=3)
        self.assertAlmostEqual(r["blocks"]["scaled_error"], 5.61, places=1)
        self.assertAlmostEqual(point["hajduch_minus_observed"], 1.9)
        self.assertAlmostEqual(point["hajduch_minus_standard"], 0)
        self.assertGreater(r["gain_interval"][1], 1)
        self.assertLess(r["gain_interval"][0], 1)

    def test_two_measured_fiber_spectra(self):
        from gravity.material_universality.exchange_clock.records import fiber_bands

        r = fiber_bands()
        self.assertEqual(len(r["comparison"]["points"]), 16)
        self.assertEqual(r["standard"]["status"], "PASS")
        self.assertEqual(r["status"], "PASS")
        self.assertLess(r["metrics"]["rms_phase_0_8_pi"], r["phase_blind_rms"][1])

    def test_pound_snider_inversions_and_cross_calibration(self):
        from gravity.material_universality.exchange_clock.records import (
            endpoint_transfer,
            pound_snider,
        )

        report = pound_snider()
        (point,) = report["comparison"]["points"]
        self.assertAlmostEqual(point["hajduch_minus_observed"], 0.001)
        self.assertAlmostEqual(
            report["height_combination"]["weighted_mean"] + 0.002, 0.9990, places=4
        )
        self.assertAlmostEqual(report["systematic_limit"], 0.0100)
        self.assertLess(report["metrics"]["minimum_stat_errors"], 0.01)
        controls = endpoint_transfer()
        self.assertLess(controls[0]["most_favourable_pull"], -5)
        self.assertLess(abs(controls[1]["most_favourable_pull"]), 1)
        self.assertGreater(controls[2]["most_favourable_pull"], 5)

    def test_scattering_directly_on_the_finite_stream(self):
        from gravity.material_universality.exchange_clock.carrier import (
            lattice_interface,
        )

        coarse = lattice_interface(F(1, 8), 2)
        fine = lattice_interface(F(1, 64), 2)
        self.assertTrue(coarse["flux_sum"].contains(1))
        self.assertTrue(fine["flux_sum"].contains(1))
        self.assertLess(fine["delay"].high - fine["delay"].low, F(1, 10**18))
        self.assertLess(
            abs(fine["delay"].low - F(77, 300)), abs(coarse["delay"].low - F(77, 300))
        )
        self.assertLess(
            abs(fine["reflection"].low - F(1, 16)),
            abs(coarse["reflection"].low - F(1, 16)),
        )

    def test_receiver_is_on_a_stream_site_and_resolves_first_support(self):
        from gravity.material_universality.exchange_clock.carrier import interface_front

        upper = interface_front(1, 2)
        lower = interface_front(1, 3)
        self.assertEqual(upper["cells"], [13, 15])
        self.assertEqual(upper["receiver_first_clock"], F(7, 30))
        self.assertEqual(upper["first_tick"], 28)
        self.assertGreater(lower["first_probability"].low, 0)
        self.assertGreater(
            upper["first_probability"].low, lower["first_probability"].high
        )
