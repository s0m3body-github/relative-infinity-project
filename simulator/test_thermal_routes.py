import cmath
from math import pi, sqrt
from unittest import TestCase

from foundations.local_dynamics.motion_phase.molecular_qutrit.broadening import line
from foundations.local_dynamics.motion_phase.molecular_qutrit.broadening.sequence import (
    PLAIN,
)


class ThermalRoutes(TestCase):
    def test_each_schedule_is_fourier_on_resonance(self):
        for seq in (PLAIN, line.A + [(0, 1, 0)], line.B + [(1, 1, 0)]):
            for spacing in (0.36, 1.08):
                phase = line.pulse([1, 0, 0], [0, 0, 0], seq, spacing)[0] * sqrt(3)
                for i in range(3):
                    result = line.pulse(
                        [int(i == j) for j in range(3)], [0, 0, 0], seq, spacing
                    )
                    for k, v in enumerate(result):
                        self.assertLess(
                            abs(v - phase * cmath.exp(2j * pi * i * k / 3) / sqrt(3)),
                            2e-14,
                        )

    def test_conditional_reduction(self):
        for active in (0, 1):
            for r in (0, 0.4, 1):
                self.assertEqual(
                    line.conditional([0.5, 0.4], [0, 0], r, active),
                    line.conditional([0.5, 0.4], [0, 0], -r, active),
                )
            self.assertEqual(line.conditional([0.5, 0.4], [0, 0], 1, active), (0, 0))
        self.assertAlmostEqual(line.conditional([0.5, 0.25], [0.1, 0], 1, 0)[0], -0.05)

    def test_carrier_quadrature_resolution(self):
        for model in ("shared", "free", "profile-measured", "profile-pulses"):
            coarse, fine = (line.carrier_case(model, n) for n in (180, 360))
            for route in ("A", "B"):
                for x, y in zip(coarse[route], fine[route]):
                    self.assertLess(abs(x - y), 2e-10)
