import math
import unittest

from gravity.compact_binary.strong_fall.moving_shell.stress.delay import impedance
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure import (
    stellar,
)


class OneStellarProfile(unittest.TestCase):
    def test_uniform_star_has_kelvin_period_and_uniform_inertia(self):
        body = stellar.polytrope(0)
        self.assertAlmostEqual(body.inertia, 2 / 5, places=8)
        self.assertAlmostEqual(body.binding, 3 / 5, places=8)
        self.assertAlmostEqual(body.frequency2, 4 / 5, places=8)
        self.assertAlmostEqual(body.apsidal, 3 / 4, places=8)

    def test_known_lane_emden_solution_and_energy_integral(self):
        body = stellar.polytrope(1)
        self.assertAlmostEqual(body.surface, math.pi, places=8)
        self.assertAlmostEqual(body.inertia, 2 / 3 * (1 - 6 / math.pi**2), places=8)
        self.assertAlmostEqual(body.apsidal, (15 / math.pi**2 - 1) / 2, places=8)
        for n in (1, 1.5, 2, 3):
            body = stellar.polytrope(n)
            self.assertAlmostEqual(body.binding, 3 / (5 - n), places=7)
            self.assertAlmostEqual(
                body.frequency2 * body.inertia, 8 * body.binding / 15
            )

    def test_one_coordinate_against_resolved_fluid(self):
        star = stellar.polytrope(1.5)
        finer = stellar.polytrope(1.5, steps_per_unit=512)
        self.assertAlmostEqual(star.frequency2, finer.frequency2, places=7)
        self.assertAlmostEqual(star.apsidal, 0.1433, places=4)
        self.assertLess(2.119, star.frequency2)
        self.assertLess(star.frequency2 / 2.119, 1.06)
        self.assertLess(1.5 * star.inertia / star.frequency2, star.apsidal)

    def test_same_spin_work_for_both_radiation_laws(self):
        star = stellar.polytrope(1.5).response
        args = (765, 0.24, 0.48, 0.037, 0.014)
        old = impedance.circular(*args, spin=1)
        row = impedance.circular(*args, spin=1, stars=(star, star))
        rest = impedance.circular(*args, stars=(star, star))
        self.assertAlmostEqual(
            row["times_s"][0] / old["times_s"][0], math.sqrt(0.8 / star.frequency2)
        )
        spin = row["energy_balance"]["spin_feedback"]
        self.assertAlmostEqual(
            spin / old["energy_balance"]["spin_feedback"], star.inertia / 0.2
        )
        for key in ("candidate", "reference"):
            self.assertAlmostEqual(rest[key] / row[key], 1 - spin)
        self.assertAlmostEqual(
            row["candidate"] / row["energy_balance"]["decay_from_work"], 1
        )

    def test_distinct_stars_exchange_and_enclosure(self):
        first = stellar.polytrope(0).response
        second = stellar.polytrope(1.5).response
        axes = (0.25, 0.5, 0.04, 0.015)
        direct = impedance.circular(760, *axes, spin=0.8, stars=(first, second))
        other = impedance.circular(
            760, axes[1], axes[0], axes[3], axes[2], spin=0.8, stars=(second, first)
        )
        box = impedance.bounds(
            760,
            ((0.24, 0.26), (0.49, 0.51)),
            ((0.039, 0.041), (0.014, 0.016)),
            1,
            stars=(first, second),
        )
        for key in ("candidate", "reference", "phase_rad"):
            self.assertAlmostEqual(direct[key] / other[key], 1)
            self.assertLessEqual(box[key][0], direct[key])
            self.assertLessEqual(direct[key], box[key][1])

    def test_registered_comparisons_and_tight_pulsar_exclusion(self):
        from .evidence import evaluate

        for case, outcomes in (
            ("j0651-structured-radiation", (True, True)),
            ("j0348-structured-radiation", (False, False)),
            ("j2222-structured-radiation", (True, True)),
        ):
            with self.subTest(case=case):
                (row,) = evaluate(case=case)
                self.assertEqual(
                    (row["status"] == "PASS", row["standard"]["status"] == "PASS"),
                    outcomes,
                )
                (point,) = row["comparison"]["points"]
                self.assertAlmostEqual(
                    point["hajduch_minus_observed"],
                    point["hajduch"] - point["observed"],
                )
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure import (
            study,
        )

        checks = study.pulsar_sensitivity()
        self.assertLess(
            checks["tabulated"]["upper_fs_s"], checks["observed_band_fs_s"][0]
        )
        self.assertLess(checks["critical_frequency2_at_corner"], 2.1185)
        self.assertGreater(checks["tabulated"]["radius_at_band_edge_solar"], 0.075)

    def test_external_clock_uses_shapiro_only_masses_and_applies_motion_once(self):
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure import (
            study,
        )

        result = study.j2222()
        self.assertEqual(result["nominal"]["masses"], [1.312, 1.81])
        (point,) = result["comparison"]["points"]
        self.assertAlmostEqual(point["observed"], 250.9 - 279.4 + 14.2)
        self.assertEqual(point["observed_se"], 7.6)
        self.assertLess(
            abs(point["hajduch_minus_standard"]), result["maximum_delay_effect_fs_s"]
        )
        self.assertLess(result["maximum_delay_effect_fs_s"], 0.001)
        self.assertLess(result["maximum_spin_effect_fs_s"], 0.001)

    def test_spectroscopic_entry_agrees_with_the_dimensional_orbit(self):
        from gravity.compact_binary.j0651.secondary import orbit
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay import (
            material,
        )

        period, k1, k2, inc, r1, r2 = 765.2, 616.9, 325, 84.4, 0.216, 0.083
        m1 = orbit.primary_mass(period, k1, k2, inc)
        axis = (
            orbit.projected_orbit(k1, k2, inc)
            * period
            / (2 * math.pi * material.SOLAR_RADIUS)
        )
        stars = stellar.polytrope(1.5).response, stellar.polytrope(0).response
        spectral = orbit.optical_decay(k1, k2, inc, r1, r2, 0.72, stars=stars)
        direct = impedance.circular(
            period, m1, m1 * k1 / k2, r1 * axis, r2 * axis, 0.72, stars=stars
        )
        for key in ("candidate", "reference", "quarter"):
            self.assertAlmostEqual(spectral[key] / direct[key], 1)

    def test_every_positive_return_before_the_fundamental_obeys_the_clock_bound(self):
        from cmath import exp
        from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure import (
            study,
        )

        certificate = study.passive_clock_bound(2.1185)
        edge = certificate["slowest_fs_s"]
        self.assertLess(edge, study.pulsar_sensitivity()["observed_band_fs_s"][0])
        self.assertGreater(certificate["mass_ratio_log_slope_floor"], 0)
        self.assertGreater(
            certificate["minimum_wd_angle_rad"], certificate["maximum_ns_angle_rad"]
        )
        self.assertGreater(
            certificate["minimum_anchor_angle_rad"] * 2,
            certificate["maximum_ns_angle_rad"],
        )
        for m, q, r in (
            (0.166, 11.44, 0.075),
            (0.17, 11.7, 0.06),
            (0.178, 11.96, 0.055),
        ):
            body = stellar.Response(0.2, 2.1185)
            row = study.pulsar_rate(body, m, q, r, study.prior.NS_RANGE[1])
            beta = float(impedance.delayed_share(m, m * q))
            a, b = beta * q / (1 + q), beta / (1 + q)
            wd, ns = [4 * math.pi * t / row["period_s"] for t in row["times_s"]]
            floor = abs(1 - a + a * exp(-1j * wd)) ** 2
            for weight in (0, 0.25, 0.5, 0.75, 1):
                transfer = (
                    1
                    - beta
                    + a * (weight * exp(-1j * wd) + (1 - weight) * exp(-0.27j * wd))
                )
                transfer += b * (weight + (1 - weight) * exp(-1j * ns))
                self.assertGreaterEqual(abs(transfer) ** 2 + 1e-14, floor)
                self.assertLessEqual(
                    row["reference"] * 1e15 * abs(transfer) ** 2, edge + 1e-9
                )
        exact = study.pulsar_rate(stellar.Response(0.2, 2.1185), 0.166, 11.44, 0.075, 0)
        self.assertAlmostEqual(edge, exact["candidate"] * 1e15, places=8)
