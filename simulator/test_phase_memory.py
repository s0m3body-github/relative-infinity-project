import unittest

from foundations.five_dimensional_model.clock_and_fall.ring.timing import (
    phase_memory as memory,
)


class CausalMaterialResponse(unittest.TestCase):
    def test_three_cloud_detector_keeps_the_middle_cloud_twice(self):
        self.assertAlmostEqual(memory.curvature_contrast((5.0, 8.0, 11.0)), 0.0)
        self.assertAlmostEqual(memory.curvature_contrast((5.0, 9.0, 11.0)), -2.0)

    def test_material_oscillator_step_and_opposite_sign_lobe(self):
        from math import cos, exp, pi, sin

        # A constant input for one second, and a unit-area impulse at zero time.
        gamma, omega = 1.5, 6.0
        q = complex(gamma, -omega)
        expected = (
            1.0
            - (
                (1.0 - exp(-gamma) * complex(cos(omega), sin(omega)))
                / q
                * complex(1.0, -gamma / omega)
            ).real
        )
        self.assertAlmostEqual(
            memory.oscillator_phase((0.0, 0.5, 1.0), 0.5, gamma, omega), expected
        )
        self.assertAlmostEqual(
            memory.negative_weight(gamma, omega), 1.0 / (exp(pi * gamma / omega) - 1.0)
        )
        with self.assertRaises(ValueError):
            memory.oscillator_phase((0.0, 1.0), 1.0, 0.0, omega)

    def test_return_is_the_signed_prefix_before_readout(self):
        # A phase rate +2 then -3 rad/s, read at two seconds.
        trace = (0.0, 2.0, -1.0)
        for delay, expected in (
            (0.0, -1.0),
            (0.5, 0.5),
            (1.0, 2.0),
            (2.0, 0.0),
            (9.0, 0.0),
        ):
            self.assertAlmostEqual(memory.delayed_phase(trace, 1.0, delay), expected)
        self.assertAlmostEqual(
            memory.mixture_phase(trace, 1.0, ((0.0, 0.2), (1.0, 0.8))), 1.4
        )
        with self.assertRaises(ValueError):
            memory.mixture_phase(trace, 1.0, ((0.0, -0.2), (1.0, 1.2)))
        with self.assertRaises(ValueError):
            memory.mixture_phase(trace, 1.0, ((0.0, 0.5),))

    def test_common_response_at_different_pulse_spacings(self):
        short = (0.0, 0.5, 1.0)
        long = (0.0, 1.0, 2.0)
        self.assertEqual(memory.delayed_phase(short, 0.5, 1.5), 0.0)
        self.assertEqual(memory.delayed_phase(long, 1.0, 1.5), 0.5)

    def test_exponential_return_for_constant_and_signed_rates(self):
        from math import exp

        tau = 0.3
        self.assertAlmostEqual(
            memory.exponential_phase((0.0, 1.0, 2.0), 1.0, tau),
            2.0 - tau * (1.0 - exp(-2.0 / tau)),
        )
        self.assertAlmostEqual(
            memory.exponential_phase((0.0, 2.0, -1.0), 1.0, tau),
            -1.0 - tau * (1.0 - exp(-1.0 / tau)) * (2.0 * exp(-1.0 / tau) - 3.0),
        )
        self.assertEqual(memory.exponential_phase((0.0, 2.0, -1.0), 1.0, 0.0), -1.0)

    def test_guard_on_late_mass_transfers_between_apparatus(self):
        # Short instrument reaches at most 5 and has closed by the cut.
        # Its lower allowed reading of 4 requires at most one fifth late.
        late = memory.late_fraction_bound(5.0, 4.0)
        self.assertAlmostEqual(late, 0.2)
        self.assertAlmostEqual(memory.lower_with_late_fraction(3.0, -2.0, late), 2.0)
        self.assertEqual(memory.lower_with_late_fraction(3.0, 4.0, late), 3.0)
        self.assertEqual(memory.late_fraction_bound(5.0, 0.0), 1.0)
        with self.assertRaises(ValueError):
            memory.late_fraction_bound(5.0, 6.0)

    def test_return_must_pass_the_original_gradient_based_pointwise_score(self):
        # A late fraction at most .1 can lower the phase from 4 to 3.5
        # and increase the 1-sigma position sensitivity from .2 to at most .25.
        score = memory.pointwise_lower_pull(4.0, -1.0, 0.2, 0.7, 0.1, 2.0, 0.4)
        self.assertAlmostEqual(score, 1.5 / (0.25**2 + 0.4**2) ** 0.5)
        self.assertEqual(
            memory.pointwise_lower_pull(4.0, -1.0, 0.2, 0.7, 0.1, 5.0, 0.4), 0.0
        )
