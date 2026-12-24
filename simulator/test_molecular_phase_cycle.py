from fractions import Fraction as F
import unittest

from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_cycle import design


class PhaseCycle(unittest.TestCase):
    def test_exact_cosine_moments_and_even_averages(self):
        for degree in (1, 2):
            for edge in (F(0), F(1, 2), F(3, 5)):
                nodes, weights = design.rule(degree, edge)
                for k in range(degree + 1):
                    self.assertEqual(sum(w * x**k for x, w in zip(nodes, weights)), 1)
                self.assertEqual(
                    sum(map(abs, weights)), design.sharp_gain(degree, edge)
                )

    def test_noise_and_second_harmonic(self):
        for degree, expected in ((1, F(5, 3)), (2, F(41, 9))):
            self.assertEqual(design.sharp_gain(degree), expected)
        nodes, weights = design.rule(1)
        self.assertEqual(sum(w * (2 * x * x - 1) for x, w in zip(nodes, weights)), -1)
        self.assertEqual(
            design.interval((F(1), F(2)), (F(1, 20), F(1, 10)), weights),
            (F(131, 60), F(149, 60)),
        )

    def test_outside_supported_domain(self):
        for degree, edge in ((0, F(1, 2)), (3, F(0)), (1, F(-1)), (2, F(1))):
            with self.assertRaises(ValueError):
                design.rule(degree, edge)
