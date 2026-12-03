"""Calibrate an internal energy transfer without a clock, then change the envelope."""

import unittest
from fractions import Fraction as Q


class AbsorbingDrive(unittest.TestCase):
    def test_passive_ports_cannot_fund_the_old_rate_proportional_energy(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.forecast import (
            rate_storage_test,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.material import (
            CONTROL,
            FORECAST,
        )

        for pulse in (CONTROL, FORECAST):
            for eta in (Q(1, 64), Q(1, 10**18)):
                entry = rate_storage_test(pulse, eta)
                self.assertGreater(
                    entry["witness_requested"], entry["witness_available"]
                )
        entry = rate_storage_test(FORECAST, Q(1, 64))
        self.assertGreater(
            entry["midpoint_requested"], 18 * entry["midpoint_available"]
        )

    def test_retention_deadline_and_packet_refinement(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.forecast import (
            packet_check,
            retention_window,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.material import (
            CONTROL,
            FORECAST,
        )

        self.assertEqual(retention_window(), Q(47, 72))
        for pulse in (CONTROL, FORECAST):
            fine = packet_check(pulse, 128)
            self.assertLessEqual(abs(fine["signed_error"]), fine["worst_bound"])
            self.assertLess(fine["worst_bound"], Q(1, 500000))

    def test_protocol_and_signed_forecast_are_frozen(self):
        import hashlib

        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.forecast import (
            calculate,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.material import (
            PROTOCOL,
        )

        self.assertEqual(
            hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
            "ac6ea7564eb2e96a046e2ef8b2426e2b96afd209cdf128b571b784a50266589d",
        )
        for key, direct in (
            ("reference", "-0.2009072222680772"),
            ("forecast", "-0.17337379067901865"),
        ):
            low, high = calculate()[key]["nominal"]
            self.assertLess(abs(Q(direct) - (low + high) / 2), Q(1, 10**13))

    def test_separate_material_measurement_keeps_both_signed_residuals(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.optics import (
            report,
        )

        r = report()
        (p,) = r["comparison"]["points"]
        self.assertEqual(p["observed"], 61.0)
        self.assertEqual(p["observed_se"], 6.0)
        self.assertTrue(0 < p["hajduch_minus_observed"] < 6)
        self.assertTrue(-6 < p["standard_minus_observed"] < 0)

    def test_published_optics_fix_all_three_positive_ports(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.material import (
            INPUT,
            sheet,
        )

        t = Q(INPUT["sheet_transmission"])
        p = sheet(t)
        a, r = p.absorbed, p.reflected
        self.assertTrue(0 < a < Q(1, 40))
        self.assertTrue(0 < r < Q(1, 1000))
        self.assertEqual(p.incident, 1 + a + r)
        self.assertLess(abs(1 / p.incident - t), Q(1, 10**17))
        self.assertEqual(r, a**2 / 4)

    def test_new_envelope_is_not_a_rescale_or_shift(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.material import (
            CONTROL,
            FORECAST,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.source import (
            CENTER,
            START,
            WIDTH,
            moment,
            polynomial_integral,
        )

        self.assertEqual(
            [CONTROL.moment(i) for i in range(4)], [moment(i) for i in range(4)]
        )
        self.assertEqual(FORECAST.cumulative(CENTER), Q(1093, 8192))
        self.assertEqual(FORECAST.moment(1), Q(2, 7))
        for i in range(4):
            self.assertEqual(
                FORECAST.moment(i),
                polynomial_integral(
                    lambda t, i=i: t**i * FORECAST.rate(t), START, START + WIDTH, 12 + i
                ),
            )

    def test_sheets_store_energy_locally_and_momentum_balances_at_every_time(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.material import (
            FORECAST,
            ledger,
            sheet,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.contact import (
            HALF_WIDTH,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.source import (
            CENTER,
            START,
        )

        p = sheet(Q("0.977"))
        for t in (START, START + HALF_WIDTH, CENTER + HALF_WIDTH, Q(1, 2), 1):
            s = ledger(t, FORECAST, p)
            self.assertEqual(s["energy_sum"], 0)
            self.assertEqual(s["one_side_momentum_sum"], 0)
        self.assertEqual(
            ledger(START + HALF_WIDTH, FORECAST, p)["stored_each_sheet"], 0
        )
        self.assertEqual(
            ledger(CENTER + HALF_WIDTH, FORECAST, p)["stored_each_sheet"],
            p.absorbed * Q(1093, 8192),
        )
        self.assertEqual(
            ledger(1, FORECAST, p)["central_light_recaptured_per_side"], p.reflected
        )

    def test_same_kernels_recover_original_clocks(self):
        from foundations.local_dynamics.contact_clock.recoil.driven import (
            echo,
            reflection,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.forecast import (
            kernels,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.material import (
            CONTROL,
        )
        from foundations.local_dynamics.contact_clock.recoil.driven.source import A

        a, r = kernels(CONTROL, A, echo.R)
        for new, old in (
            (a, echo.clock()["bounds"]),
            (r, reflection.clock()["bounds"]),
        ):
            self.assertLess(max(new[0], old[0]), min(new[1], old[1]))

    def test_clock_forecast_and_shared_optical_interval(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.forecast import (
            calculate,
        )

        p = calculate()
        self.assertLess(p["forecast"]["finite_recoil_interval"][1], 0)
        self.assertLess(
            p["forecast"]["finite_recoil_interval"][1], p["forecast"]["transparent"][0]
        )
        self.assertGreater(
            p["forecast_minus_reference"]["finite_recoil_interval"][0], 0
        )
        self.assertLess(
            p["forecast_minus_reference"]["port_interval"][1]
            - p["forecast_minus_reference"]["port_interval"][0],
            p["forecast"]["port_interval"][1] - p["forecast"]["port_interval"][0],
        )

    def test_recoil_of_a_mixed_sheet_and_finite_error_budget(self):
        from foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.recoil import (
            budget,
            scattering_state,
        )

        a, r, j, q = Q(1, 40), Q(1, 2000), Q(2, 3), Q(1, 10**12)
        s = scattering_state(j, a, r, q)
        self.assertLessEqual(s["p_minus"][1], 1)
        self.assertLessEqual(s["backward_doppler"][1], 1)
        self.assertEqual(s["p_plus"], 1 + 2 * (a + r) * q * j)
        lo, hi = s["proper_internal_energy_per_E"]
        self.assertEqual(hi, a * j)
        self.assertLess(hi - lo, Q(1, 10**15))
        self.assertLess(budget(q), Q(1, 100000))
