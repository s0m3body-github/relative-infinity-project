"""Finite traction, source reconstruction, shell clock and measured radiation."""

import unittest
from fractions import Fraction as F

from gravity.compact_binary.strong_fall.moving_shell.stress import (
    exchange,
    junction,
    records,
)
from gravity.compact_binary.strong_fall.moving_shell.kick import response


class DirectionalStress(unittest.TestCase):
    def test_face_momentum_including_tangential_component(self):
        n = (F(3, 5), F(4, 5), F(0))
        left = (F(2), F(-1), F(4))
        jump = F(7, 3)
        right = tuple(v + jump * a for v, a in zip(left, n))
        a, b = [exchange.traction(g, n) for g in (left, right)]
        self.assertEqual(
            tuple(y - x for x, y in zip(a, b)),
            tuple(jump * (x + y) / 2 for x, y in zip(left, right)),
        )

    def test_ten_sources_and_two_escaping_components(self):
        self.assertEqual(exchange.source_rank(), 10)
        channels = exchange.coasting_dyads()
        self.assertEqual(exchange.kernel(channels[0], channels[0]), 1)
        self.assertEqual(
            exchange.kernel(channels[0], exchange.dyad((F(3, 5), 0, 0))), F(17, 8)
        )
        t = ((4, 3, 5, 4), (3, 7, 2, 3), (5, 2, -1, 5), (4, 3, 5, 4))
        self.assertEqual(exchange.kernel(t, t), (7 + 1) ** 2 + 4 * 2**2)

    def test_exact_power_and_null_spherical_source(self):
        self.assertEqual(
            exchange.mean_flux(((1, 0, 0), (0, -1, 0), (0, 0, 0))), F(2, 5)
        )
        self.assertEqual(exchange.mean_flux(((2, 0, 0), (0, 2, 0), (0, 0, 2))), 0)
        self.assertEqual(
            exchange.mean_flux(((3, 1, 2), (1, 4, 0), (2, 0, 5))), F(12, 5)
        )

    def test_layer_composition_and_rest_equation(self):
        for v in (0, F(3, 5)):
            outer, cut, inner = F(4, 5), F(9, 10), F(1)
            whole = junction.layer(outer, inner, v)
            parts = junction.layer(outer, cut, v) + junction.layer(cut, inner, v)
            self.assertTrue(whole.overlaps(parts))
            self.assertLess(whole.high - whole.low, F(1, 10**18))
            if v == 0:
                self.assertTrue(whole.contains(F(9, 50)))
            else:
                self.assertLess(whole.high, F(9, 50))

    def test_echo_forecasts_on_identical_clock(self):
        early, late = (junction.clock(t)["echo"] for t in (False, True))
        self.assertGreater(late.low, 0)
        self.assertLess(late.high, early.low)
        self.assertLess(early.high - early.low, F(1, 10**18))
        for storage in (0, 1):
            old = (
                response.solve(storage, True)["echo"]
                - response.solve(storage, False)["echo"]
            )
            self.assertFalse((late - early).overlaps(old))

    def test_work_of_an_affine_cell_and_its_two_parts(self):
        points = ((0, 0, 0), (2, 0, 0), (1, 3, 0), (1, 1, 1))
        z = (0, 4, 11, 8)
        work, g = exchange.cell_work(points, z)
        self.assertEqual(g, (2, 3, 3))
        self.assertEqual(work, 22)
        mid = (1, 0, 0)
        self.assertEqual(
            sum(
                exchange.cell_work(t, v)[0]
                for t, v in (
                    ((points[0], mid, *points[2:]), (0, 2, 11, 8)),
                    ((mid, *points[1:]), (2, 4, 11, 8)),
                )
            ),
            work,
        )
        # Map x -> x + s*y with the field marks fixed. The odd part is exact.
        s = F(1, 8)

        def shear(sign):
            return exchange.cell_work(
                [(x + sign * s * y, y, z0) for x, y, z0 in points], z
            )[0]

        self.assertEqual((shear(1) - shear(-1)) / (2 * s), -2 * g[0] * g[1])

    def test_spherical_focusing_obstruction_between_finite_stations(self):
        d = junction.optical_curvature(F(1, 5), F(1, 16))
        self.assertGreater(d["second_difference"].low, 0)
        self.assertGreaterEqual(d["second_difference"].low, d["convexity_bounds"].low)
        self.assertLessEqual(d["second_difference"].high, d["convexity_bounds"].high)
        self.assertTrue(
            junction.optical_curvature(0, F(1, 16))["second_difference"].contains(0)
        )

    def test_rescaling_cannot_repair_both_frozen_calibrations(self):
        bounds = records.common_strength()
        self.assertLess(bounds["j0348"][1].high, bounds["j0737"][0].low)
        self.assertGreater(bounds["separation"].low, F(2, 100))

    def test_source_contraction_matches_coasting_contacts(self):
        from foundations.local_dynamics.contact_clock.recoil import pair

        for t in exchange.coasting_dyads():
            for s in exchange.coasting_dyads():
                a, b = (tuple(d[0][j] / d[0][0] for j in (1, 2, 3)) for d in (t, s))
                self.assertEqual(exchange.kernel(t, s), pair.weight(a, b))

    def test_angular_quadrature_on_an_eccentric_orbit(self):
        e = F(17, 113)
        self.assertEqual(
            exchange.eccentric_numerator(e), 1 + F(73, 24) * e**2 + F(37, 96) * e**4
        )
        self.assertTrue(records.projected_decay(*records.AXES).low > F(125, 100))
        self.assertAlmostEqual(
            float(records.projected_decay(*records.AXES).low),
            -records.double_reference(*records.AXES),
            places=12,
        )

    def test_velocity_calibration_and_a_joint_stellar_witness(self):
        r = records.chime_report()
        from simulator.comparison import rows
        from gravity.compact_binary.strong_fall.moving_shell.stress import optical

        manifest = rows(optical.HERE / "raw-frames.csv")
        self.assertEqual(len({f["dp_id"] for f in manifest}), 68)
        for exposure in range(1, 35):
            self.assertEqual(
                {f["detector"] for f in manifest if int(f["exposure_id"]) == exposure},
                {"Norma III", "Marlene"},
            )
        fits = r["same_spectrum_velocity_controls"]
        self.assertEqual(
            [fits[k]["n"] for k in ("selected", "all", "night1", "night2")],
            [25, 34, 7, 18],
        )
        self.assertAlmostEqual(fits["selected"]["semi_amplitude_km_s"], 351, delta=0.5)
        self.assertLess(
            r["metrics"]["forecast_high"],
            r["timing_band_with_factor_three_galactic_terms"][0],
        )
        witness = r["stellar_grid_feasible_example"]["decay_fs_s"]
        self.assertLess(r["metrics"]["observed_low"], witness)
        self.assertLess(witness, r["metrics"]["observed_high"])
        self.assertGreater(
            r["gaia_dr3_parallax_mas"][1], 30 * r["parallax_separation_at_2_1_kpc_mas"]
        )
        a, b = r["independent_controls"]
        self.assertAlmostEqual(
            b["ellipsoidal_fraction"] / a["ellipsoidal_fraction"],
            (b["mass_solar"] / a["mass_solar"]) ** (-1 / 6),
            places=12,
        )

    def test_radial_inertia_from_a_finite_velocity(self):
        # Hold R_areal fixed. Remove the zeroth order value, bound the next term
        # before comparing with the derivative obtained from the logarithm.
        from math import log

        b, v = F(4, 5), F(1, 1000)
        rest = junction.layer(b, 1, 0)
        moving = junction.layer(b, 1, v)
        slope = (moving - rest) / (v * v)
        target = log(float(b)) / 2
        remainder = 3 * v * v * (1 / b**2 - 1) / 16
        self.assertLessEqual(target, float(slope.low))
        self.assertLessEqual(float(slope.high), target + float(remainder))
        # Splitting a finite gap halves the proposed nonadditive squared-jump correction.
        cut = (1 + b) / 2
        diff = v * v * ((1 - b) ** 2 - (1 - cut) ** 2 - (cut - b) ** 2)
        self.assertEqual(diff, v * v * (1 - b) ** 2 / 2)

    def test_measured_binary_outcomes(self):
        for report, passes in (
            (records.pulsar_report, True),
            (records.eclipse_report, True),
            (records.double_report, True),
            (records.chime_report, False),
        ):
            data = report()
            self.assertEqual(data["status"] == "PASS", passes)
            self.assertEqual(data["standard"]["status"] == "PASS", passes)
