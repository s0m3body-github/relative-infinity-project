"""Finite spherical work, clock calibration and recoverable information about the source."""

import unittest
from fractions import Fraction as F


class ShellWork(unittest.TestCase):
    def test_comoving_pieces_join_and_match_moving_gr_junction(self):
        from gravity.spherical_collapse.shell_work.work import source_mass, add_shell
        from foundations.finite_math.two_body_echo.radial import junction_mass

        for s in (F(1), F(5, 4), F(5, 3)):
            scale = 10**18 * 3**4 * 7**2
            r = F(12)
            q = F(3)
            a, b = F(1, 3), F(2, 7)
            m = source_mass(q, r, s)
            expected = source_mass(q + a + b, r, s)
            low, high = add_shell(m, r, s, a + b, scale)
            self.assertTrue(low <= expected <= high)
            self.assertEqual((low, high), (expected, expected))
            intermediate, upper = add_shell(m, r, s, a, scale)
            self.assertEqual(intermediate, upper)
            self.assertEqual(
                add_shell(intermediate, r, s, b, scale), (expected, expected)
            )
        self.assertEqual(
            add_shell(0, 12, 1, F(2, 3), 10**15), junction_mass([(12, F(2, 3))], 10**15)
        )

        # Independently prepared Israel normals 1 and 7/8 at u=3/4 give mu=R/8.
        r = F(24)
        s = F(5, 4)
        inside = r * (s * s - 1) / 2
        outside = r * (s * s - F(7, 8) ** 2) / 2
        self.assertEqual(add_shell(inside, r, s, r / 8, 10**18), (outside, outside))

    def test_four_finite_masses_recover_the_whole_compatibility_polynomial(self):
        from gravity.spherical_collapse.shell_work.work import (
            metric_defect,
            interpolate,
        )

        r = F(16)
        h = F(1, 7)
        samples = (4, 5, 6, 7)
        query = F(23, 4)
        for cubic in (0, F(3, 5)):
            v = lambda x: x * x / (2 * r) + cubic * x**3 / (6 * r * r)
            rows = [
                (q, v(q), (v(q + h) - v(q - h)) / (2 * h)) for q in map(F, (1, 2, 3))
            ]
            values = [metric_defect(m, rows) for m in samples]
            self.assertEqual(
                interpolate(samples, values, query), metric_defect(query, rows)
            )
            self.assertEqual(all(d == 0 for d in values), cubic == 0)

    def test_a_speed_dependent_work_preserves_rest_and_changes_light(self):
        from gravity.spherical_collapse.shell_work.work import (
            source_mass,
            radial_metric,
            ppn,
        )

        for lam in (0, 1, F(-1, 3)):
            r = F(30)
            q = F(4)
            s = F(5, 4)
            k = 1 + lam * (s * s - 1)
            self.assertEqual(source_mass(q, r, 1, lam), q - q * q / (2 * r))
            m = source_mass(q, r, s, lam)
            lapse2, ruler2 = radial_metric(m, r, lam)
            self.assertEqual((s - k * q / r) ** 2, lapse2 * (1 + ruler2 * (s * s - 1)))
            self.assertEqual(ppn(lam), (1 - lam, 1 - lam))

    def test_two_finite_observers_receive_the_same_change_of_exterior_mass(self):
        from gravity.spherical_collapse.shell_work.work import boundary_loss, local_work

        r, s = F(20), F(60)
        start, end = F(2), F(3, 2)
        # Midpoint secant is exact for every finite packet, in the chosen boundary energy coordinate.
        for old, new in ((F(2), F(3, 2)), (F(1), F(2, 3))):
            self.assertEqual(
                local_work(old, new, r), (old - new) * (1 - (old + new) / (2 * r))
            )
        for radius in (r, s):
            lo, hi = boundary_loss(start, end, radius, 10**16)
            self.assertGreater(lo, start - end)
            self.assertLess(hi - lo, F(1, 10**14))
        self.assertGreater(
            boundary_loss(start, end, r, 10**16)[0],
            boundary_loss(start, end, s, 10**16)[1],
        )

        # A finite monotone flux sum in outgoing Vaidya independently encloses the same pulse energy.
        from gravity.static_fields.compare_static_gravity import root_bounds

        pieces = 16
        width = (start - end) / pieces
        for radius in (r, s):
            d = [
                root_bounds(1 - 2 * (end + j * width) / radius, 10**18)
                for j in range(pieces + 1)
            ]
            lower = sum(width / x[1] for x in d[:-1])
            upper = sum(width / x[0] for x in d[1:])
            a, b = boundary_loss(start, end, radius, 10**18)
            self.assertTrue(lower < a <= b < upper)

    def test_exterior_mass_gradient_includes_all_outer_shells(self):
        from gravity.spherical_collapse.shell_work.work import layers_at_rest

        # The outer shell has an irrational interior lapse. Enclose its effect on the inner load.
        radii = [F(12), F(20)]
        mus = [F(4), F(2)]
        lo, hi, slopes = layers_at_rest(radii, mus, 10**18)
        step = F(1, 10**6)
        for i in range(2):
            plus = list(mus)
            minus = list(mus)
            plus[i] += step
            minus[i] -= step
            p = layers_at_rest(radii, plus, 10**20)
            n = layers_at_rest(radii, minus, 10**20)
            approx = (p[0] - n[0]) / (2 * step)
            self.assertLess(abs(approx - sum(slopes[i]) / 2), F(1, 10**12))
        self.assertLess(slopes[0][1], 1 - mus[0] / radii[0])

    def test_solar_boundary_flux_uses_external_calibrations_and_preserves_rate_degeneracy(
        self,
    ):
        from gravity.spherical_collapse.shell_work.solar import solar_result
        from simulator.evidence import evaluate

        d = solar_result()
        self.assertEqual(len(d["wind_scans"]), 3)
        self.assertGreater(d["ulysses_valid_hours"], 100000)
        self.assertGreater(d["sorce_valid_days"], 5000)
        for case in ("solar-mass-loss-epm", "solar-mass-loss-messenger"):
            one = d["rates"][case]
            self.assertTrue(6.6 < one["photon"] < 6.9)
            self.assertTrue(0.1 < one["neutrino"] < 0.24)
            self.assertTrue(1 < one["wind"] < 6)
            self.assertAlmostEqual(
                one["observed"] - one["predicted"], one["g_drift_at_unit_radiation"]
            )
            (record,) = evaluate("ideal", case)
            point = record["comparison"]["points"][0]
            self.assertAlmostEqual(
                point["hajduch_minus_standard"], point["hajduch"] - point["standard"]
            )

    def test_vlba_chromatic_and_corona_free_records_remain_distinct(self):
        from gravity.spherical_collapse.shell_work.radio import radio_result

        d = radio_result()
        self.assertEqual(d["coordinate_count"], 20)
        self.assertLess(d["fits"]["corona_free"]["reduced_chi2"], 2)
        self.assertTrue(d["fits"]["corona_free"]["lambda_se"] < 0.001)
        self.assertGreater(
            d["fits"]["15GHz"]["zero_chi2"], d["fits"]["corona_free"]["zero_chi2"]
        )
        self.assertGreater(d["flat_rulers_rms_mas"], 10)

    def test_two_packet_widths_select_the_binding_table_on_a_finite_grid(self):
        from gravity.spherical_collapse.shell_work.work import grid_certificate

        grid = [F(j * j, 32) for j in range(7)]
        masses = [5, F(11, 2), 6, F(13, 2)]
        good = grid_certificate(1, grid, masses)
        self.assertTrue(good["compatible"])
        self.assertEqual(good["curvature"], F(1, 16))
        self.assertEqual(good["work_by_load"], [F(j, 16) for j in range(1, 6)])
        self.assertEqual(len(good["triples"]), 4)
        for candidate in (
            [v + F(j**3, 5000) for j, v in enumerate(grid)],
            [v + F(j % 2, 1000) for j, v in enumerate(grid)],
        ):
            self.assertFalse(grid_certificate(1, candidate, masses)["compatible"])
        # A purely staggered binding has zero centered work at both resolutions.
        exceptional = grid_certificate(1, [F(j % 2, 25) for j in range(7)], masses)
        self.assertTrue(exceptional["compatible"])
        self.assertEqual(exceptional["curvature"], 0)
        self.assertTrue(exceptional["staggered_ambiguity"])

    def test_finite_work_error_from_four_defects(self):
        from gravity.spherical_collapse.shell_work.work import (
            gain_prediction,
            metric_defect,
        )

        q = [F(1), F(2), F(4)]
        rows = [(v, v * v / 32, v / 16) for v in q]
        rows[-1] = (q[-1], q[-1] ** 2 / 32, F(29, 100))
        masses = [5, F(11, 2), 6, F(13, 2)]
        defects = [metric_defect(m, rows) for m in masses]
        predicted, bound = gain_prediction(rows, masses, list(map(abs, defects)))
        self.assertEqual(predicted, F(1, 4))
        self.assertLessEqual(abs(predicted - rows[-1][-1]), bound)
        self.assertEqual(gain_prediction(rows, masses, [0] * 4), (predicted, 0))

    def test_ordinary_dust_conserves_both_masses_and_returns_the_test_fall(self):
        from gravity.spherical_collapse.shell_work.work import (
            dust_motion,
            add_shell,
            relative_clock_squared,
        )
        from gravity.orbits.mercury.orbit import precession
        from gravity.solar_deflection.eclipse import ppn_limb
        from gravity.spherical_collapse.shell_work.work import ppn

        # Work backwards from a moving rational configuration and a finite rest load.
        r = F(24)
        q = F(2)
        mu = F(1)
        s = F(5, 4)
        from gravity.spherical_collapse.shell_work.work import source_mass

        inside = source_mass(q, r, s)
        outside = add_shell(inside, r, s, mu, 10**18 * 3)[0]
        u2, accel = dust_motion(inside, outside, mu, r)
        self.assertEqual(u2, s * s - 1)
        self.assertEqual(accel, -(outside + inside) / (2 * r * r) - mu**2 / (4 * r**3))
        self.assertEqual(relative_clock_squared(2, 12, 24), F(4, 5))
        for lam in (0, 1, F(-1, 4)):
            beta, gamma = ppn(lam)
            self.assertEqual(
                precession(beta, gamma) / precession(1, 1) - 1,
                F(2, 3) * (ppn_limb(gamma) / ppn_limb(1) - 1),
            )

    def test_collinear_work_still_requires_stationary_clocks_at_the_sampled_masses(
        self,
    ):
        from gravity.spherical_collapse.shell_work.work import grid_certificate

        grid = [F(j * j, 32) for j in range(7)]
        result = grid_certificate(1, grid, [6, 7, 8, 9])
        self.assertFalse(result["compatible"])
        self.assertTrue(all(not any(t["defects"]) for t in result["triples"]))

    def test_contracting_a_closed_shell_and_radiating_the_work_give_different_finite_records(
        self,
    ):
        from gravity.spherical_collapse.shell_work.study import contraction

        r = contraction()
        self.assertEqual((r["closed_mass"], r["cooled_mass"]), (F(15, 4), F(7, 2)))
        self.assertTrue(
            F("0.3380") < r["heat_load"][0] <= r["heat_load"][1] < F("0.3382")
        )
        self.assertGreater(r["detected_energy"][0], F(1, 4))
        self.assertLess(r["detected_energy"][1], r["heat_load"][0])
        self.assertEqual(r["free_fall_change"], F(1, 16384))
        self.assertEqual(r["clock_ratio_squared"], [F(226, 241), F(114, 121)])

    def test_equal_source_and_clocks_admit_two_material_accelerations(self):
        from gravity.spherical_collapse.shell_work.work import (
            surface_acceleration,
            surface_load,
        )

        q, r = F(4), F(16)
        self.assertEqual(surface_acceleration(q, r, 1, 0), -F(1, 128))
        self.assertEqual(surface_acceleration(q, r, 1, F(1, 768)), 0)
        # Work for a constant surface pressure composes at any intervening radius.
        w = F(1, 1000)
        q1 = surface_load(q, r, 15, w)
        q2 = surface_load(q1, 15, 14, w)
        self.assertEqual(q2, surface_load(q, r, 14, w))
        # Recover the local acceleration independently using energy at two nearby radii.
        from gravity.spherical_collapse.shell_work.work import source_mass

        s = F(5, 4)
        m = source_mass(q, r, s)
        h = F(1, 10**6)

        def u_squared(radius):
            load = surface_load(q, r, radius, w)
            return (m / load + load / (2 * radius)) ** 2 - 1

        secant = (u_squared(r + h) - u_squared(r - h)) / (4 * h)
        self.assertLess(abs(secant - surface_acceleration(q, r, s, w)), F(1, 10**13))
