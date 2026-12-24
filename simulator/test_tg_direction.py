import math
import unittest
from fractions import Fraction

from foundations.five_dimensional_model.clock_and_fall import tg_direction as tg
from foundations.five_dimensional_model.clock_and_fall.ring import phase
from foundations.five_dimensional_model.clock_and_fall.ring.timing import trajectories
from foundations.five_dimensional_model.clock_and_fall.ring.timing import directional_bound as ball


class TGDirectionTests(unittest.TestCase):
    def test_ring_symmetry_and_force_with_finite_error(self):
        for r in (Fraction(0), Fraction(1, 10), Fraction(1, 2)):
            (low, high), (glow, ghigh) = tg.ring_intervals(1, r, 24)
            self.assertLess(float(high - low), 1e-14)
            self.assertLess(float(ghigh - glow), 4e-14)
            if not r:
                self.assertEqual((low, high, glow, ghigh), (1, 1, 0, 0))
                continue
            x = float(r)
            angles = [2 * math.pi * j / 128 for j in range(128)]
            distances = [math.hypot(math.cos(a) - x, math.sin(a)) for a in angles]
            self.assertAlmostEqual(float(low), math.fsum(1 / d for d in distances) / 128, places=14)
            pull = math.fsum((math.cos(a) - x) / d**3 for a, d in zip(angles, distances)) / 128
            self.assertAlmostEqual(float(glow), pull, places=13)
            self.assertGreater(glow, r / 2)
        with self.assertRaises(ValueError):
            tg.ring_intervals(1, 1)

    def test_sector_scalar_control_and_signed_directional_response(self):
        for offset in (0.0, -0.005):
            read = tg.sector_moments(offset, 3)
            original_mesh = tg.sector_moments(offset, 1, angular_panels=4)
            for z in (0.0, 0.063, -0.11):
                monopole, quadrupole = read(z)
                self.assertAlmostEqual(
                    original_mesh(z)[0], trajectories.sector(offset, panels=4)(z), places=12
                )
                self.assertAlmostEqual(monopole, original_mesh(z)[0], places=8)
                self.assertAlmostEqual(quadrupole, read(-z)[1], places=11)
                self.assertLessEqual(-monopole / 2, quadrupole)
                self.assertLessEqual(quadrupole, monopole)
                if offset == 0:
                    independent = 0.0
                    for y, w in phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, 4):
                        s = z - y
                        a, b = math.hypot(phase.INNER, s), math.hypot(phase.OUTER, s)
                        independent += w * (3 * s * s / (a * b) - 1) / (a + b) / phase.HEIGHT
                    self.assertAlmostEqual(quadrupole, independent, places=10)

    def test_survey_derivatives_follow_the_material_beam_axis(self):
        delta = 1e-6
        left, right = (tg.sector_moments(x, 4) for x in (-delta, delta))
        centre = tg.sector_moments(0, 4)
        for z in (0.0, 0.064, -0.12):
            gx, gz = tg.axis_gradients(z, 4)
            self.assertAlmostEqual(gx, (right(z)[1] - left(z)[1]) / (2 * delta), places=5)
            self.assertAlmostEqual(
                gz, (centre(z + delta)[1] - centre(z - delta)[1]) / (2 * delta), places=5
            )

    def test_pointwise_intervals_with_shared_directional_gain(self):
        # A gain-dependent survey uncertainty can give two disjoint allowed tails.
        self.assertEqual(tg.quadratic_intervals(1, 0, -1), [(-1.0, 1.0)])
        self.assertEqual(tg.quadratic_intervals(-1, 0, 1), [(-math.inf, -1.0), (1.0, math.inf)])
        self.assertEqual(tg.quadratic_intervals(0, -2, 1), [(0.5, math.inf)])
        self.assertEqual(tg.quadratic_intervals(0, 0, 1), [])
        self.assertEqual(tg.intersection([(-1, 1)], [(1, 3)]), [(1, 1)])
        self.assertEqual(tg.allowed_gain(0.02, 0.01, 0, 0.01, (0, 0), (0, 0)), [(-4.0, 0.0)])

    def test_survey_polynomial_at_an_oblique_placement(self):
        radius, height, d = 0.073, 0.045, 0.005
        distance = math.hypot(radius, height)
        direction = (0.35, -0.48, 0.8)
        a, b, q = d * radius / distance**2, -d * height / distance**2, (d / distance) ** 2
        p = {}
        for (i, j, k), terms in ball.expansion().items():
            p[i, j, k] = sum(v * a**h * b**z * q**n for (h, z, n), v in terms) / distance
        value = sum(
            v * math.prod(t**n for t, n in zip(direction, powers)) for powers, v in p.items()
        )
        x, y, z = [d * t for t in direction]
        direct = sum(
            w
            / math.sqrt(
                (radius * math.cos(th) - x) ** 2
                + (radius * math.sin(th) - y) ** 2
                + (height + z) ** 2
            )
            for th, w in phase.gauss4(-trajectories.ANGLE, trajectories.ANGLE, 16)
        ) / (2 * trajectories.ANGLE)
        self.assertLess(abs(value - direct), (d / distance) ** 5 / (distance - d))

    def test_all_real_exclusion_needs_opposite_derivatives_and_both_signed_misses(self):
        falling = dict(
            coefficients=[[[0, 0, 0], 1.0, -1.0]],
            scalar_error_rad=0.0,
            directional_error_rad=0.0,
            observed=0.0,
            statistical_se=0.1,
        )
        rising = dict(falling, coefficients=[[[0, 0, 0], 1.0, 1.0]])
        self.assertTrue(ball.split_test(falling, rising)["excluded_all_real_gains"])
        self.assertFalse(ball.split_test(falling, falling)["excluded_all_real_gains"])
        self.assertFalse(
            ball.split_test(falling, dict(rising, observed=1.1))["excluded_all_real_gains"]
        )
