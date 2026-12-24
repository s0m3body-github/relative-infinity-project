"""A sourced dust sphere, local light fronts and two physical clock records."""

from fractions import Fraction as F
from unittest import TestCase

from gravity.spherical_collapse import collapse, reference


class CollapseTests(TestCase):
    def test_enclosed_mass_and_work_on_subdivision(self):
        self.assertEqual(collapse.enclosed_mass(5, 10), F(1, 8))
        self.assertEqual(collapse.enclosed_mass(20, 10), 1)
        for saturated in (False, True):
            outer = collapse.work(1, 10, F(4, 5), saturated)
            pieces = collapse.work(1, 10, 2, saturated) + collapse.work(
                1, 2, F(4, 5), saturated
            )
            self.assertEqual(outer, pieces)
            self.assertEqual(
                collapse.work(1, 10000, 9999, saturated), F(1, 9999 * 10000)
            )

    def test_fronts_and_homogeneous_dust(self):
        for radius, expected in ((2, 1), (1, 0), (F(4, 5), -1)):
            self.assertEqual(collapse.front_sign(1, 10, radius), expected)
            self.assertEqual(collapse.front_sign(1, 10, radius, True), 1)
        # Two shells at one tenth of their respective initial radius.
        center = collapse.acceleration(F(1, 8), F(1, 2)) / 5
        self.assertEqual(collapse.acceleration(1, 1) / 10, center)
        self.assertEqual(collapse.acceleration(1, 1, True) / 10, center / 4)
        self.assertEqual(collapse.vacuum_mass_slope(1, False), 0)
        self.assertEqual(collapse.vacuum_mass_slope(1, True), F(1, 2))

    def test_clock_events_on_either_side_of_crossing(self):
        grid = collapse.PulseGrid(96)
        saturated = collapse.PulseGrid(96, saturated=True)
        self.assertEqual(grid.pulse(0).arrival, (0, 0))
        for t in (1, 40):
            self.assertEqual(grid.pulse(t), saturated.pulse(t))
        for t in (1, 45, F(195, 4), 49):
            observed = grid.pulse(t)
            standard = reference.pulse(t)
            self.assertLessEqual(
                max(observed.radius[0], standard.radius[0]),
                min(observed.radius[1], standard.radius[1]),
            )
            if t < 49:
                self.assertLessEqual(
                    max(observed.arrival[0], standard.arrival[0]),
                    min(observed.arrival[1], standard.arrival[1]),
                )
            else:
                self.assertIsNone(observed.arrival)
                self.assertIsNone(standard.arrival)
                self.assertIsNotNone(saturated.pulse(t).arrival)
        self.assertLess(grid.crossing_time[1], 49)
        self.assertGreater(grid.crossing_time[0], F(195, 4))

    def test_refined_receiver_clock_and_finite_domain(self):
        coarse = collapse.PulseGrid(48).pulse(F(195, 4))
        fine = collapse.PulseGrid(192).pulse(F(195, 4))
        self.assertLess(
            fine.arrival[1] - fine.arrival[0],
            (coarse.arrival[1] - coarse.arrival[0]) / 8,
        )
        self.assertLess(fine.arrival[1] - fine.arrival[0], F(1, 4000))
        with self.assertRaises(ValueError):
            collapse.PulseGrid(48).pulse(50)

    def test_equal_source_history_and_clock_budget_still_allow_escape(self):
        radius = F(4, 5)
        kinetic = collapse.work(1, 10, radius)
        ruler = collapse.transported_ruler2(1, 10, radius, deform=True)
        self.assertEqual(ruler - kinetic, F(1, 5))
        self.assertLess(collapse.transported_ruler2(1, 10, radius) - kinetic, 0)
        self.assertEqual(
            collapse.transported_ruler2(1, 10, 3, deform=True),
            collapse.transported_ruler2(1, 10, 3),
        )
        last = reference.pulse(F(99, 2))
        self.assertGreater(last.radius[0], F(2, 5))
        self.assertEqual(collapse.escape_speed_floor(1, F(2, 5)), F(1, 70))

    def test_stationary_exterior_from_two_independent_releases(self):
        radius = F(3, 2)
        first = (F(9, 10), collapse.work(1, 10, radius))
        second = (F(19, 20), collapse.work(1, 20, radius))
        product, norm = collapse.stationary_transfer(first, second)
        self.assertEqual((product, norm), (1, F(1, 3)))
        self.assertNotEqual(norm, 1 - collapse.load_fraction(1 / radius, True))
        first = (first[0], collapse.work(1, 10, F(4, 5)))
        second = (second[0], collapse.work(1, 20, F(4, 5)))
        self.assertEqual(collapse.stationary_transfer(first, second)[1], -F(1, 4))

    def test_measured_rocket_clock_gain(self):
        from simulator.evidence import evaluate

        (record,) = evaluate(case="gravity-probe-a-clock")
        (observed,) = record["comparison"]["points"]
        self.assertEqual(observed["observed_se"], 70)
        self.assertEqual(observed["hajduch_minus_observed"], -2.5)
        self.assertEqual(observed["standard_minus_observed"], -2.5)
        self.assertEqual(observed["hajduch_minus_standard"], 0)

    def test_last_central_signal_precedes_surface_trapping(self):
        center = reference.center_boundary_time()
        self.assertTrue(47 < center[0] <= center[1] < F(95, 2))
        surface = reference.proper_time(F(3))
        self.assertLess(center[1], surface[0])
        self.assertGreater(reference.pulse(F(95, 2)).radius[0], 2)
        direct = reference.center_boundary_time(1)
        self.assertLessEqual(max(center[0], direct[0]), min(center[1], direct[1]))

    def test_same_central_flash_is_emitted_while_entire_source_is_on_common_law(self):
        t = F(95, 2)
        self.assertLess(reference.center_boundary_time()[1], t)
        self.assertLess(t, reference.proper_time(F(2))[0])
        transit, surface = reference.central_surface(t)
        self.assertLess(reference.proper_time(F(3))[1], transit[0])
        self.assertTrue(F(4, 5) < surface[0] <= surface[1] < 1)
        self.assertEqual(collapse.escape_speed_floor(1, F(4, 5)), F(2, 45))

    def test_saturated_final_flash_against_closed_form(self):
        t = F(99, 2)
        fitted = collapse.PulseGrid(96, True).pulse(t).arrival
        analytic = reference.saturated_arrival(t)
        self.assertLessEqual(max(fitted[0], analytic[0]), min(fitted[1], analytic[1]))

    def test_every_work_cell_uses_the_same_mass_and_acceleration(self):
        for saturated in (False, True):
            grid = collapse.PulseGrid(24, saturated)
            for z in grid.nodes:
                if saturated and z == 1:
                    continue
                radius = grid.radius(z)
                self.assertEqual(
                    collapse.work(1, 10, radius, saturated), collapse.ENERGY2 * z * z
                )
                self.assertEqual(
                    2 * collapse.acceleration(1, radius, saturated) * grid.weight(z), -1
                )
