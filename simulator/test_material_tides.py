"""Finite directional work, exterior tides and measured responses of matter."""

from fractions import Fraction as F
import unittest


class MaterialTides(unittest.TestCase):
    def test_four_nonzero_angular_separations_recover_the_local_work(self):
        from gravity.material_tides.surface import (
            ring_stiffness,
            local_stiffness,
            finite_stiffness,
        )

        for ell in (1, 2, 3, 4):
            self.assertEqual(finite_stiffness(ell, 4, F(1, 8)), local_stiffness(ell))
        eta = F(1, 7)
        self.assertEqual(ring_stiffness(2, eta), 4 - 3 * eta)
        self.assertEqual(ring_stiffness(3, eta), 10 - 15 * eta + 5 * eta**2)
        self.assertNotEqual(finite_stiffness(5, 4, F(1, 8)), local_stiffness(5))
        self.assertEqual(finite_stiffness(5, 5, F(1, 10)), local_stiffness(5))

    def test_two_contact_rings_represent_all_three_measured_stiffnesses(self):
        from gravity.material_tides.surface import two_node_polynomial, ring_stiffness

        # A three-ring positive measure, with two distinct equivalent Gaussian nodes.
        distribution = [(F(1, 12), F(1, 4)), (F(1, 3), F(1, 2)), (F(3, 4), F(1, 4))]
        z = [sum(w * h**k for h, w in distribution) for k in range(4)]
        u, v = two_node_polynomial(z)
        self.assertEqual(z[2] - u * z[1] + v * z[0], 0)
        self.assertEqual(z[3] - u * z[2] + v * z[1], 0)
        self.assertGreater(z[2] * z[0], z[1] ** 2)
        gains = [
            sum(w * ring_stiffness(l, h) for h, w in distribution) for l in (2, 3, 4)
        ]
        self.assertLess(gains[1] / gains[0], F(10, 4))
        self.assertLess(gains[2] / gains[0], F(18, 4))
        self.assertEqual(
            two_node_polynomial([F(1), F(1, 3), F(1, 9), F(1, 27)]), (F(2, 3), F(1, 9))
        )

    def test_free_surface_elastic_work_reproduces_analytic_love_solution(self):
        from gravity.material_tides.solid import (
            radial_solution,
            love,
            reference_love,
            layer_height,
        )

        for l in range(2, 9):
            a, b, normal, shear = radial_solution(l)
            self.assertEqual(a + b, 1)
            self.assertEqual(shear, 0)
            for stiffness in (0, F(3, 2), F(7, 3)):
                self.assertEqual(love(l, stiffness), reference_love(l, stiffness))
        # Identical outer boundary, density jumps and mass. Displacing the inner boundary changes gravity.
        flat = layer_height(2, [F(1, 2), 1], [1, 1], [0, 1])
        bulged = layer_height(2, [F(1, 2), 1], [1, 1], [1, 1])
        self.assertEqual(bulged - flat, F(1, 30))
        self.assertEqual(layer_height(2, [1], [1], [1]), F(3, 5))

    def test_dipole_quadrupole_coupling_and_finite_energy_reciprocity(self):
        from gravity.material_tides.angular import (
            sector_matrix,
            addition,
            BASIS,
            norm,
            at,
        )

        n = (F(3, 5), 0, F(4, 5))
        for l in (2, 3):
            coeff = addition(l, n)
            self.assertEqual(sum(v * at(p, n) for p, v in zip(BASIS[l], coeff)), 1)
        up = sector_matrix(2, 3, 0)
        down = sector_matrix(3, 2, 0)
        for i, row in enumerate(up):
            for j, b in enumerate(row):
                self.assertEqual(norm(BASIS[3][i]) * b, norm(BASIS[2][j]) * down[j][i])
        # Projection of x P2(x) onto degree three is (3/5) P3(x).
        a = addition(2, (1, 0, 0))
        b = addition(3, (1, 0, 0))
        self.assertEqual(
            [sum(v * w for v, w in zip(row, a)) for row in up], [F(3, 5) * v for v in b]
        )

    def test_finite_step_preserves_energy_and_exterior_clock_has_a_tail_bound(self):
        from gravity.material_tides.surface import (
            oscillator_step,
            phase_error,
            exterior_order,
        )

        h = F(1, 20)
        x, v = F(3, 7), F(2, 9)
        x1, v1 = oscillator_step(x, v, 9, h)
        self.assertEqual(v1 * v1 + 9 * x1 * x1, v * v + 9 * x * x)
        self.assertEqual(oscillator_step(x1, v1, 9, -h), (x, v))
        self.assertEqual(phase_error(3, 1, 100), F(27, 120000))
        L, bound = exterior_order(F(1, 2), F(1, 1000))
        self.assertLessEqual(bound, F(1, 1000))
        self.assertGreater(2 * bound, F(1, 1000))

    def test_scan_widths_and_minimax_lower_bound_are_retained(self):
        from gravity.material_tides.drops import experiment, sample_feasible

        r = experiment()
        self.assertEqual(len(r["samples"]), 6)
        self.assertEqual(r["minimax_steps"], F(15, 8))
        self.assertTrue(all(sample_feasible(s, F(15, 8)) for s in r["samples"]))
        self.assertFalse(sample_feasible(r["samples"][0], F(15, 8) - F(1, 100000)))
        self.assertFalse(sample_feasible(r["samples"][0], 1))
        self.assertTrue(all(sample_feasible(s, 1, F(5, 100)) for s in r["samples"]))

    def test_lunar_shape_and_gravity_are_separate_and_common_calibration_propagates(
        self,
    ):
        from gravity.material_tides.lunar import experiment
        from simulator.evidence import evaluate

        r = experiment()
        self.assertTrue(0.040 < r["height_prediction"] < 0.041)
        self.assertTrue(0.010 < r["third_prediction"] < 0.011)
        self.assertGreater(abs(r["third_pull"]), 7)
        self.assertEqual(len(r["orders"]), 3)
        for key in (
            "molten-drop-shape-modes",
            "lunar-tide-height",
            "lunar-tide-degree-three",
            "lunar-tide-angular-orders",
        ):
            (item,) = evaluate("ideal", key)
            for point in item["comparison"]["points"]:
                self.assertAlmostEqual(
                    point["hajduch_minus_standard"],
                    point["hajduch"] - point["standard"],
                )

    def test_entirely_finite_angular_readout_with_rational_directions(self):
        from gravity.material_tides.cubature import circle, tilts, ring_readout
        from gravity.material_tides.angular import monomial_mean
        from gravity.material_tides.surface import ring_stiffness

        circles = circle()
        latitudes = tilts()
        self.assertTrue(
            all(w > 0 and x * x + y * y == 1 for x, y, w in circles + latitudes)
        )
        for k in range(9):
            self.assertEqual(
                sum(w * z**k for z, s, w in latitudes), monomial_mean((0, 0, k))
            )
            if k:
                total_re = total_im = F(0)
                for x, y, w in circles:
                    re, im = F(1), F(0)
                    for _ in range(k):
                        re, im = re * x - im * y, re * y + im * x
                    total_re += w * re
                    total_im += w * im
                self.assertEqual((total_re, total_im), (0, 0))
        # Exact two-angle evaluation for a zonal fourth-degree mode, after conditioning on azimuthal symmetry.
        zonal = ring_readout(4, F(3, 5), F(4, 5))
        self.assertEqual(zonal, ring_stiffness(4, F(2, 5)) / 9)
        from gravity.spherical_collapse.shell_work.work import interpolate

        angles = [
            (F(24, 25), F(7, 25)),
            (F(12, 13), F(5, 13)),
            (F(4, 5), F(3, 5)),
            (F(3, 5), F(4, 5)),
        ]
        for l in (2, 3, 4):
            value = interpolate(
                [1 - c for c, _ in angles],
                [(2 * l + 1) * ring_readout(l, c, s) for c, s in angles],
                0,
            )
            self.assertEqual(value, (l - 1) * (l + 2))

    def test_range_rate_variations_and_orbit_step_control(self):
        from gravity.material_tides.range_observable import range_variation
        from gravity.material_tides.extract_tables import DATA
        import json

        a, b = ((0, 0, 0), (0, 1, 0)), ((2, 0, 0), (0, 3, 0))
        da, db = ((4, 2, 1), (3, 1, 2)), ((2, 5, 4), (1, 3, 2))
        self.assertEqual(range_variation(a, b, da, db), 1)
        self.assertEqual(range_variation(b, a, db, da), 1)
        self.assertEqual(range_variation(a, b, da, da), 0)
        data = json.loads((DATA / "range_geometry.json").read_text())
        self.assertLess(
            data["circle_check"]["fine_relative_error"],
            data["circle_check"]["coarse_relative_error"] / 10,
        )
        self.assertEqual(data["epochs"], 47280)
        for tag in (
            "range_2d_empirical",
            "range_2d_states",
            "range_3d_empirical",
            "range_2d_coarse",
        ):
            self.assertEqual(len(data["fits"][tag]["k3"]), 4)
            self.assertGreater(data["fits"][tag]["unresolved_rate_m_s"], 0)

    def test_dated_lunar_forecast_uses_only_the_early_visible_april_arcs(self):
        from gravity.material_tides.arc_forecast import experiment

        r = experiment()
        self.assertEqual(len(r["rows"]), 13)
        self.assertEqual(r["calibration_days"], [1, 3, 6, 9, 12, 14])
        self.assertEqual(r["reserved_days"], [16, 18, 22, 24, 26, 28, 30])
        self.assertEqual(len(r["scenarios"]["centered_2d"]["predictions"]), 7)
        self.assertIn("clipped", r["rows"][7]["interval"])
        self.assertIn("covered", r["rows"][4]["interval"])
        from gravity.material_tides.lunar import experiment as lunar

        self.assertEqual(len(lunar()["reciprocal_degree_two"]["predictions"]), 2)

    def test_shear_work_kernel_fixes_signed_directional_response(self):
        from gravity.material_tides.shear_work import kernel, shear_gain, radial_moment
        from gravity.material_tides.solid import radial_solution

        for ell in (2, 3):
            self.assertEqual(
                radial_moment(kernel(ell, ell, oriented=False)), radial_solution(ell)[2]
            )
        weights = kernel(2, 3)
        self.assertEqual(set(weights), {3, 5, 7})
        whole = radial_moment(weights, power=1)
        self.assertEqual(
            whole,
            radial_moment(weights, power=1, outer=F(1, 2))
            + radial_moment(weights, power=1, inner=F(1, 2)),
        )
        q = F(3, 2)
        up = shear_gain(2, 3, q, 1)
        down = shear_gain(3, 2, q, 1)
        self.assertEqual(down, F(7, 5) * up)
        self.assertLess(up, 0)
        self.assertEqual(shear_gain(2, 3, 0, 1), 0)

    def test_independent_spherical_strain_and_finite_radial_certificate(self):
        from gravity.material_tides.cubature import tilts
        from gravity.material_tides.shear_work import (
            kernel,
            finite_profile,
            radial_moment,
        )
        from gravity.material_tides.solid import radial_solution

        def components(l, r, z, s):
            a, b, _, _ = radial_solution(l)
            P, dP, ddP = (
                ((3 * z * z - 1) / 2, 3 * z, 3)
                if l == 2
                else ((5 * z**3 - 3 * z) / 2, (15 * z * z - 3) / 2, 15 * z)
            )
            U = V = dU = dV = F(0)
            for k, c in [(l - 1, a), (l + 1, b)]:
                t = F(k + 2, l * (l + 1))
                U += c * r**k
                V += t * c * r**k
                dU += k * c * r ** (k - 1)
                dV += k * t * c * r ** (k - 1)
            return [
                dU * P,
                (U * P + V * (s * s * ddP - z * dP)) / r,
                (U * P - V * z * dP) / r,
                -s * dP * (dV + (U - V) / r) / 2,
            ]

        coeff = kernel(2, 3)
        for radius in (F(1, 5), F(3, 4), F(1)):
            total = F(0)
            for z, s, w in tilts():
                e2, e3 = [components(l, radius, z, s) for l in (2, 3)]
                total += w * z * sum(u * v * m for u, v, m in zip(e2, e3, (1, 1, 1, 2)))
            self.assertEqual(
                2 * radius**2 * total / F(3, 35),
                sum(c * radius**n for n, c in coeff.items()),
            )
        target = radial_moment(coeff, power=1)
        for cells in (2, 17):
            low, high = finite_profile(
                [F(2 * i + 1, 2 * cells) for i in range(cells)], 1
            )
            self.assertLessEqual(low, target)
            self.assertLessEqual(target, high)
            self.assertEqual(high - low, F(83, 21 * cells))
