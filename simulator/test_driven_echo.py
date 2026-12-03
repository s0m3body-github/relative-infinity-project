"""One controlled impulse while the flash is already on its way."""

import unittest
from fractions import Fraction as Q


class DrivenEcho(unittest.TestCase):
    def test_packets_pay_each_impulse_at_the_local_arrival(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.source import (
            A,
            ledger,
        )

        cut = A / 2
        for t in (Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(2)):
            row = ledger(t, cut)
            self.assertEqual(
                row["body_plus"] + row["field_plus"], row["emitted_per_side"]
            )
            self.assertEqual(
                row["crossed_plus"], row["body_plus"] + row["between_cut_and_body"]
            )
            self.assertEqual(row["body_minus"], -row["body_plus"])
            self.assertEqual(row["energy_change"], 0)
        self.assertEqual(ledger(Q(1, 4), cut)["body_plus"], 0)
        self.assertEqual(ledger(Q(3, 4), cut)["body_plus"], 1)

    def test_empty_clock_and_cubic_reception_with_finite_log_bounds(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.echo import clock

        quiet = clock(drive=False)
        self.assertEqual(quiet["bounds"], (0, 0))
        direct = clock()
        altered = clock(tidal_contact=Q(1, 64))
        self.assertLess(direct["bounds"][1] - direct["bounds"][0], Q(1, 10**11))
        self.assertLess(altered["bounds"][1], direct["bounds"][0])

    def test_material_direction_and_gravitational_momentum_on_opposite_sides(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.radiation import (
            far_record,
            flux,
        )

        self.assertEqual(far_record((Q(120, 169), Q(119, 169))), Q(239, 28561))
        self.assertEqual(far_record((Q(119, 169), Q(120, 169))), -Q(239, 28561))
        e, p = flux()
        self.assertGreater(e, 2 * p)
        self.assertGreater(p, 0)

    def test_journal_times_have_disjoint_epoch_calibration(self):
        from gravity.compact_binary.j0651.records import report

        r = report()
        self.assertEqual(len(r["comparison"]["points"]), 11)
        self.assertLess(max(r["controls"]), min(r["targets"]))
        self.assertTrue(
            all(
                abs(p["hajduch"] - p["standard"]) < 1e-5
                for p in r["comparison"]["points"]
            )
        )

    def test_fixed_recoil_ratio_preserves_the_signed_clock_change(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.recoil_bound import (
            absorption,
            error_budget,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.source import (
            CENTER,
            A,
            cumulative,
        )

        epsilon = Q(1, 10**9)
        b = error_budget(epsilon)
        self.assertLess(b["clock_bound"], Q(1, 10000))
        off = absorption(CENTER, epsilon)
        self.assertGreater(off["lab_time"], CENTER + A)
        self.assertEqual(off["momentum_over_E"], cumulative(CENTER))
        self.assertEqual(
            off["mass_squared_over_m2"], 1 + 2 * epsilon * cumulative(CENTER)
        )

    def test_bin_centroids_and_two_equal_moment_sources(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.echo import (
            binned_rational,
            centroid_bound,
            clock,
            third_witness,
        )

        r = sum(clock()["rational_light_clock_motion"])
        for n in (1, 7, 24, 64):
            self.assertLessEqual(abs(binned_rational(n) - r), centroid_bound(n))
        w = third_witness()
        self.assertEqual(w["moment_differences"][:3], [0, 0, 0])
        self.assertNotEqual(w["reading_difference"], 0)

    def test_far_wave_and_causal_cut_from_the_same_material(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.echo import (
            vacuum_cut,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.radiation import (
            far_record,
            flux,
            news,
        )

        self.assertEqual(far_record((1, 0), Q(1, 64)), 1)
        self.assertEqual(news(0, Q(2, 7)), 0)
        self.assertEqual(news(Q(1, 4), 1), 0)
        cut = vacuum_cut()
        self.assertLess(cut["density"][1], 0)
        self.assertLess(cut["traction"], 0)
        self.assertEqual(
            cut["traction"] / 48, cut["integrated_traction_41_over_48_to_7_over_8"]
        )
        self.assertNotEqual(flux(0), flux(Q(1, 64)))

    def test_eclipse_forecast_uncertainties_are_shared_across_nights(self):
        from gravity.compact_binary.j0651.records import report

        r = report()
        self.assertEqual(len(r["extension"]["days"]), 8)
        d = r["model_records"]["point_masses"]
        self.assertGreater(d["covariance_s2"][-2][-1], 0)
        self.assertGreater(
            abs(r["model_records"]["synchronous"]["pdot"]), abs(d["pdot"])
        )
        self.assertLessEqual(
            r["diagnostics"]["minimum_joint_square"], d["joint_square"]
        )
        self.assertLess(
            r["extension"]["point_masses"]["joint_square"],
            r["extension"]["constant_period"]["joint_square"],
        )
        self.assertEqual(r["observed_BJD_TDB"][-1], "2456065.118766")

    def test_each_emission_bin_has_positive_energy_and_contacts_conserve_it(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.source import (
            START,
            WIDTH,
            cumulative,
            cumulative_moment,
            moment,
            polynomial_integral,
            profile,
        )

        self.assertEqual(cumulative_moment(START + WIDTH, 1), moment(1))
        self.assertEqual(cumulative(START + WIDTH), 1)
        for k in range(4):
            self.assertEqual(
                polynomial_integral(
                    lambda t, k=k: t**k * profile(t), START, START + WIDTH, 8 + k
                ),
                moment(k),
            )

    def test_reflection_delivers_the_same_impulse_with_fixed_rest_mass(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.echo import (
            clock as absorbed,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.reflection import (
            clock,
            ledger,
        )

        for t in (Q(1, 4), Q(1, 2), 1):
            event = ledger(t)
            self.assertEqual(event["body_mass_change"], 0)
            self.assertEqual(event["energy_change"], 0)
            self.assertEqual(
                event["body_plus"]
                + event["photon_plus"]
                + event["right_drive_reaction"],
                0,
            )
        self.assertEqual(ledger(1)["body_plus"], 1)
        self.assertNotEqual(clock()["bounds"], absorbed()["bounds"])

    def test_three_reservoirs_give_a_finite_causal_coasting_counterexample(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.contact import (
            HALF_WIDTH,
            RESPONSE,
            finite_contact,
            resolved_news,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.source import (
            CENTER,
            polynomial_integral,
            profile,
        )

        a = finite_contact()
        self.assertEqual(sum(a["reservoir_weights"]), 0)
        self.assertLess(a["echo_change"], -Q(1, 1000))
        self.assertEqual(a["complete_broadside_gate_change"], 0)
        self.assertLess(a["upper_at_fixed_recoil"], a["minimal_lower_at_fixed_recoil"])
        t, mu, b = CENTER + Q(1, 50), Q(1, 3), HALF_WIDTH
        average = sum(
            polynomial_integral(
                lambda x: (b - abs(x)) / b**2 * profile(t + mu * x, 3), left, right, 6
            )
            for left, right in ((-b, 0), (0, b))
        )
        self.assertEqual(resolved_news(t + b, mu), (1 - mu**2) * RESPONSE * average)
        self.assertEqual(resolved_news(t + b, 0), RESPONSE * profile(t, 3))
