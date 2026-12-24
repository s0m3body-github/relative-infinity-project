"""Shared independently specified inputs, in microseconds and angular radians."""

from dataclasses import dataclass
from math import erf, exp, log, pi, sqrt


@dataclass(frozen=True)
class Apparatus:
    pulse_us: float = 0.4
    edge_us: float = 0.010
    line_rate: float = 2 * pi * 0.020
    relaxation_rate: float = 1 / 5.5
    dephasing_rate: float = 1 / 2.4
    initial_excited: float = 0.088
    bath_excited: float = 0.088 / (0.892 + 0.088)
    ground_fidelity: float = 0.985
    excited_fidelity: float = 0.867

    def omega(self, t, angle):
        """Eq. S3 with the measured net Bloch rotation fixing the pulse area."""
        w = self.edge_us
        if not w:
            return angle / self.pulse_us
        sigma = w / sqrt(8 * log(2))
        area = (
            self.pulse_us
            - 4 * w
            + sqrt(2 * pi) * sigma * erf(2 * w / (sqrt(2) * sigma))
        )
        offset = max(0, 2 * w - min(t, self.pulse_us - t))
        return angle * exp(-0.5 * (offset / sigma) ** 2) / area


CAL = Apparatus()


def readout(state, excess, apparatus):
    """Eq. S21 effects at the end of the drive. Each selected mean has its own denominator."""

    def conditional(g, e):
        return (g * excess[0] + e * excess[2]) / (g * state[0] + e * state[2])

    return (
        conditional(1, 1),
        conditional(apparatus.ground_fidelity, 1 - apparatus.ground_fidelity),
        conditional(1 - apparatus.excited_fidelity, apparatus.excited_fidelity),
    )
