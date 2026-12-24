"""Terrestrial field transmission and independent optical/microwave measurements."""

from fractions import Fraction as F
from unittest import TestCase

from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import (
    material,
)


class LocalElectronClockTests(TestCase):
    def test_scattering_remainder_is_local_and_shrinks_geometrically(self):
        self.assertEqual(material.born_error(F(1, 100), F(1, 5), 1), F(1, 400))
        self.assertEqual(material.born_error(F(1, 100), F(1, 5), 2), F(1, 2000))
        with self.assertRaises(ValueError):
            material.born_error(F(1, 100), 1, 1)

    def test_static_material_passes_opposite_clock_signs_with_the_same_force(self):
        d, x, v, gain = 16, F(1, 100), F(7, 10000), F(99, 100)
        self.assertEqual(
            material.clock_rate(d, x, v, gain), -material.clock_rate(d, x, -v, gain)
        )
        self.assertLess(material.clock_rate(d, x, v, gain), 0)
        self.assertEqual(
            material.solar_amplitude(d, x, F(99, 100), F(999, 1000)),
            material.solar_amplitude(d, -x, F(99, 100), F(999, 1000)),
        )
        self.assertGreater(material.solar_amplitude(d, x, F(99, 100), F(999, 1000)), 0)

    def test_two_force_readings_have_an_exact_signed_clock_contrast(self):
        d = 16
        u, w = F(1, 1000), F(1, 900)
        source, ti, pt = F(1, 3000), F(1, 4000), F(1, 5000)
        for q in (u, w):
            r = material.fall_ratio(q, d, source, ti, pt)
            inv = material.excess_from_fall(r, d, source, ti, pt, F(1, 10**18))
            self.assertLessEqual(inv[0], q)
            self.assertLessEqual(q, inv[1])
            self.assertLessEqual(inv[1] - inv[0], F(1, 10**18))
        self.assertLess((1 + u) / (1 + w) - 1, 0)
        self.assertGreater(
            material.fall_ratio(w, d, source, ti, pt),
            material.fall_ratio(u, d, source, ti, pt),
        )

    def test_calendar_keeps_both_parts_of_a_flight_session(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import (
            flight,
        )

        first, second = (
            flight.dated_segments()["326-1"],
            flight.dated_segments()["326-2"],
        )
        self.assertEqual(second - first, F(51 * 5946, 86400))
        self.assertEqual(len(flight.dated_segments()), 32)
        estimates = flight.estimates()
        self.assertEqual(estimates["SUEP"]["adam"]["segments"], 19)
        self.assertGreater(estimates["SUEP"]["adam"]["slope_error"], 1)

    def test_archive_cancels_the_time_scale_and_device_zeros(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import (
            records,
        )

        observed = records.clock_contrast()
        self.assertAlmostEqual(observed[0], 0.37445, places=4)
        self.assertAlmostEqual(observed[1], 1.23548, places=4)
        self.assertLess(records.zero_leakage(), 1e-10)
        self.assertGreater(records.annual()["comparison"]["points"][0]["hajduch"], 0)

    def test_source_response_has_opposite_signed_derivative_to_clock(self):
        from cosmology.expansion_rate.acoustic.recombination.scalar.bounds import (
            charges,
        )

        u = F(1, 10**9)
        k, a, b, c = material.fall_coefficients(16, *charges())
        denominator = 1 + a * u + b * u**2 + c * u**3
        deriv = k * (denominator - u * (a + 2 * b * u + 3 * c * u**2)) / denominator**2
        self.assertEqual(-(1 + u) * deriv, material.force_per_clock(u, 16, *charges()))
        self.assertLess(material.force_per_clock(u, 16, *charges()), 0)

    def test_solar_fit_keeps_the_clock_drift_in_its_actual_observing_calendar(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import (
            records,
        )

        report = records.annual()
        self.assertAlmostEqual(
            report["cosine_drift_leakage_years"], -0.242378, places=6
        )
        self.assertGreater(report["comparison"]["points"][0]["hajduch"], 100)
        self.assertLess(report["intrinsic_amplitude_1e18"], 0.003)
        self.assertGreater(report["table_amplitude_1e18"], 0)
        self.assertLess(report["comparison"]["points"][0]["observed"], 0)

    def test_published_systematic_errors_bound_each_reference_era(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import (
            records,
        )

        budgets = records.systematic_bounds()
        self.assertAlmostEqual(
            budgets["frequency recommendations"], 2.760399258, places=7
        )
        self.assertGreater(budgets["arbitrary per evaluation"], 7)
        self.assertGreaterEqual(
            budgets["evaluation reports and frequency recommendations"],
            budgets["frequency recommendations"],
        )
        self.assertLess(
            budgets["evaluation reports and frequency recommendations"],
            budgets["arbitrary per evaluation"],
        )

    def test_equal_date_optical_ratios_leave_a_free_origin_per_component(self):
        from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import (
            records,
        )

        rows = records.table(records.HERE / "bipm-windows.csv")
        network = records.optical_components(rows)
        self.assertEqual(network["simultaneous_windows"], 17)
        self.assertEqual(len(network["components"]), 3)
        self.assertEqual(network["measurable_individual_steps"], [])
        # A third, disconnected era still permits the first step to be measured.
        settings = [
            ("1", "A", "2015"),
            ("1", "B", "2015"),
            ("2", "A", "2017"),
            ("2", "B", "2015"),
            ("3", "A", "2021"),
        ]
        toy = [
            {"start": t, "end": t, "optical": 1, "clock": c, "reference_year": e}
            for t, c, e in settings
        ]
        self.assertEqual(
            records.optical_components(toy)["measurable_individual_steps"],
            [["A", "2015", "2017"]],
        )
