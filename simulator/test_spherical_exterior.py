"""Time-dependent vacuum and exterior one-clock tests on two collapsing dust sources."""

from fractions import Fraction as F
from itertools import pairwise
from unittest import TestCase

from gravity.spherical_collapse.exterior import clouds, radar
from gravity.spherical_collapse.exterior.interval import I


class ExteriorTests(TestCase):
    def test_equal_gravitating_mass_and_distinct_resolved_motion(self):
        first, second = clouds.CLOUDS
        self.assertNotEqual(first.surface, second.surface)
        for model in ("smooth", "saturated"):
            for cloud in clouds.CLOUDS:
                self.assertEqual(sum(m for _, m in cloud.cells(16)), 1)
                self.assertEqual(cloud.mass(F(13, 5)), 1)
                half = cloud.surface / 2
                state = clouds.radius_at(cloud.mass(half), half, F(4), model)
                self.assertTrue(0 < state.low <= state.high < half)
            a = clouds.crossing_time(1, first.surface, F(3, 2), model)
            b = clouds.crossing_time(1, second.surface, F(3, 2), model)
            trigger = clouds.crossing_time(1, F(13, 5), F(8, 5), model)
            self.assertLess(b.high, a.low)
            self.assertLess(a.high, trigger.low)

    def test_independent_analytic_targets_and_local_echos(self):
        for law, low, high in (("smooth", 1383, 1384), ("saturated", 1306, 1307)):
            exact = radar.reference_ticks(law)
            self.assertTrue(low < exact.low <= exact.high < high)
            signals = radar.echo_train(clouds.CLOUDS[0], law, 8, (0, 300))
            for signal in signals:
                self.assertTrue(signal.duration.overlaps(exact))
                self.assertLess(signal.return_time.high, clouds.earliest_focus().low)

    def test_vacuum_clock_drift_with_the_previous_deformed_ruler(self):
        signals = radar.echo_train(clouds.CLOUDS[1], "ruler", 12, (0, 1200))
        delta = signals[-1].duration - signals[0].duration
        self.assertFalse(delta.contains(0))
        self.assertFalse(signals[0].duration.overlaps(radar.reference_ticks("smooth")))
        self.assertEqual(
            radar.optical_imbalance_squared(F(13, 5), F(8, 5), "ruler"), F(1125, 37888)
        )
        self.assertEqual(
            radar.optical_imbalance_squared(F(13, 5), F(8, 5), "smooth"), 0
        )

    def test_interval_signs_and_root(self):
        a = I(F(-4, 3), F(5, 7))
        b = I(F(-9, 8), F(-1, 3))
        for x in (a.low, a.high):
            for y in (b.low, b.high):
                self.assertTrue((a * b).contains(x * y))
                self.assertTrue((a / b).contains(x / y))
        root = I(F(7, 5)).sqrt()
        self.assertLessEqual(root.low**2, F(7, 5))
        self.assertGreaterEqual(root.high**2, F(7, 5))

    def test_retarded_response_starts_after_a_local_material_event(self):
        from gravity.spherical_collapse.exterior import retarded

        uniform, dense = clouds.CLOUDS
        later = retarded.front_time(uniform) * I(1 - 1 / clouds.STATION).sqrt() * 4000
        earlier = retarded.front_time(dense) * I(1 - 1 / clouds.STATION).sqrt() * 4000
        self.assertTrue(2436 < later.low < later.high < 2437)
        self.assertTrue(1820 < earlier.low < earlier.high < 1821)
        gr = radar.reference_ticks("smooth")
        for cloud in clouds.CLOUDS:
            self.assertTrue(retarded.echo(cloud, 0, 8).overlaps(gr))
        self.assertTrue(retarded.echo(uniform, 600, 8).overlaps(gr))
        self.assertGreater(retarded.echo(dense, 600, 8).low, gr.high)

    def test_resolved_mass_and_finite_work_at_two_epochs(self):
        for cloud in clouds.CLOUDS:
            at_rest = list(clouds.shell_state(cloud, 7, 0, "smooth"))
            self.assertTrue(
                all(
                    radius.contains(q) and speed.contains(0)
                    for q, _, _, radius, speed in at_rest
                )
            )
            rows = list(clouds.shell_state(cloud, 4, F(4), "smooth"))
            self.assertEqual(rows[-1][2], 1)
            self.assertTrue(all(b[3].low > a[3].high for a, b in pairwise(rows)))
            for q, _, mass, radius, speed in rows:
                # The two light-front slopes give the same geometric mass as the source cells.
                ruler2 = 1 - mass / q
                self.assertTrue((radius * (1 + speed * speed - ruler2)).contains(mass))

    def test_vacuum_light_charge_is_frame_independent_and_composes(self):
        from gravity.spherical_collapse.exterior.optics import light_charge, transfer

        u, b, frequency = F(-2, 5), F(9, 10), F(7, 5)
        speed, gamma = F(3, 5), F(5, 4)
        boosted = gamma * (u + speed * b), gamma * (b + speed * u)
        middle, last = (F(-1, 3), F(5, 6)), (F(-1, 4), F(7, 8))
        for direction in (-1, 1):
            doppler = gamma * (1 - direction * speed)
            self.assertEqual(
                light_charge(direction, frequency * doppler, *boosted),
                light_charge(direction, frequency, u, b),
            )
            intermediate = transfer(direction, frequency, (u, b), middle)
            self.assertEqual(
                transfer(direction, intermediate, middle, last),
                transfer(direction, frequency, (u, b), last),
            )
            self.assertEqual(
                transfer(direction, intermediate, middle, (u, b)), frequency
            )

    def test_one_null_equation_leaves_the_other_free(self):
        from gravity.spherical_collapse.exterior.optics import null_hessians

        self.assertEqual(null_hessians(1, F(-1, 2), 0), (0, 2))
        self.assertEqual(null_hessians(-3, 0, 3), (0, 0))

    def test_retarded_delay_has_an_independent_positive_travel_bound(self):
        from gravity.spherical_collapse.exterior import retarded

        for cloud in clouds.CLOUDS:
            baseline = radar.reference_ticks("smooth")
            bound = retarded.excess_bounds(cloud, 1200, 64)
            solved = retarded.echo(cloud, 1200, 12) - baseline
            self.assertTrue(0 < bound.low <= solved.low <= solved.high <= bound.high)
        before = retarded.excess_bounds(clouds.CLOUDS[0], 300, 8)
        self.assertEqual((before.low, before.high), (0, 0))

    def test_fourth_light_intersection_is_unique_and_survives_subdivision(self):
        from gravity.spherical_collapse.exterior.diamonds import fourth_radius, grid

        # Reverse equal optical steps from one areal radius at nonzero mass.
        center, moved = F(31, 20), F(3, 2)
        restored = fourth_radius(1, moved, moved, center)
        self.assertTrue(restored.contains(center))
        flat = fourth_radius(0, F(31, 20), F(3, 2), F(8, 5))
        self.assertTrue(flat.contains(F(31, 20)))
        coarse, fine = grid(1, 1), grid(1, 4)
        self.assertTrue(coarse.overlaps(fine))
        self.assertGreater(fine.low, F(3, 2))
        self.assertLess(fine.high, F(8, 5))
        self.assertFalse(fine.contains(F(31, 20)))
        self.assertLess(fine.high - fine.low, F(1, 10**11))

    def test_constant_mass_with_a_signal_breaks_the_four_event_identity(self):
        from gravity.spherical_collapse.exterior.retarded import four_event_check

        for enabled in (False, True):
            _, actual, predicted = four_event_check(enabled, 16)
            defect = actual - predicted
            if enabled:
                self.assertLess(defect.high, F(-1, 10000))
            else:
                self.assertTrue(defect.contains(0))

    def test_density_only_at_identical_surface_motion_and_signal_time(self):
        from gravity.spherical_collapse.exterior import retarded

        uniform, dense = clouds.MATCHED_SURFACE
        self.assertEqual(uniform.surface, dense.surface)
        self.assertNotEqual(
            uniform.mass(uniform.surface / 2), dense.mass(dense.surface / 2)
        )
        for cloud in clouds.MATCHED_SURFACE:
            self.assertEqual(cloud.mass(cloud.surface), 1)
            self.assertTrue(
                retarded.front_time(cloud).overlaps(retarded.front_time(uniform))
            )
        default = retarded.echo(uniform, 1200, 12)
        self.assertTrue(default.overlaps(retarded.echo(dense, 1200, 12)))
        uniform_ratio = clouds.surface_density_ratio(uniform, retarded.TRIGGER)
        dense_ratio = clouds.surface_density_ratio(dense, retarded.TRIGGER)
        self.assertTrue(uniform_ratio.contains(1))
        self.assertTrue(F(9, 10) < dense_ratio.low <= dense_ratio.high < F(19, 20))
        narrow_q = dense.surface * F(9999, 10000)
        mass = dense.mass(narrow_q)
        crossing = clouds.crossing_time(1, dense.surface, retarded.TRIGGER, "smooth")
        radius = clouds.radius_at(
            mass, narrow_q, (crossing.low + crossing.high) / 2, "smooth"
        )
        thin_layer = (1 - mass) / (
            1
            - (radius / retarded.TRIGGER)
            * (radius / retarded.TRIGGER)
            * (radius / retarded.TRIGGER)
        )
        mismatch = thin_layer - dense_ratio
        self.assertTrue(-F(1, 1000) < mismatch.low <= mismatch.high < F(1, 1000))
        measured = retarded.echo(
            dense, 1200, 12, strength=retarded.STRENGTH * dense_ratio
        )
        difference = measured - default
        self.assertTrue(F(-1, 5) < difference.low <= difference.high < F(-1, 20))
