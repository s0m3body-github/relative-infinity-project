"""Total reflected flux versus local time in photons/ns, conditional on the final readout."""

from functools import lru_cache
from math import pi

from .. import finite
from ..apparatus import CAL


def effects(apparatus):
    return (
        (1, 0, 1),
        (apparatus.ground_fidelity, 0, 1 - apparatus.ground_fidelity),
        (1 - apparatus.excited_fidelity, 0, apparatus.excited_fidelity),
    )


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def transpose_apply(matrix, v):
    return tuple(dot(matrix[i::3], v) for i in range(3))


@lru_cache(maxsize=128)
def finite_trace(angle_pi, steps=256, apparatus=CAL):
    """One moment insertion per original collision. Later bins propagate the readout backwards."""
    bins = []

    def collect(prior, channel, moment, bath, mu):
        bins.append((prior, channel, moment, mu))
        if len(bins) == 1:
            # bath is linear. Form the columns once to propagate effects backwards.
            columns = [bath(state) for state in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
            bath_matrix.extend(
                value for row in zip(*columns, strict=True) for value in row
            )

    bath_matrix = []
    end, _, _ = finite.propagate(angle_pi, steps, apparatus, record_bin=collect)
    terminal = effects(apparatus)
    weights = [dot(v, end) for v in terminal]
    dt_ns = apparatus.pulse_us * 1000 / steps
    flux = []
    for prior, channel, moment, mu in reversed(bins):
        emitted = finite.apply(moment, prior)
        after = [transpose_apply(bath_matrix, v) for v in terminal]
        flux.append(
            tuple(
                (mu + dot(v, emitted) / w) / dt_ns
                for v, w in zip(after, weights, strict=True)
            )
        )
        terminal = [
            transpose_apply(bath_matrix, transpose_apply(channel, v)) for v in after
        ]
    return tuple(reversed(flux))


def rk4(y, dt, field, t):
    a = field(t, y)
    b = field(t + dt / 2, tuple(v + dt * k / 2 for v, k in zip(y, a)))
    c = field(t + dt / 2, tuple(v + dt * k / 2 for v, k in zip(y, b)))
    d = field(t + dt, tuple(v + dt * k for v, k in zip(y, c)))
    return tuple(
        v + dt * (i + 2 * j + 2 * k + l) / 6 for v, i, j, k, l in zip(y, a, b, c, d)
    )


@lru_cache(maxsize=128)
def standard_trace(angle_pi, steps=512, apparatus=CAL):
    """Eq. 6 evaluated from the master equation and the adjoint of its generator."""
    angle = float(angle_pi) * pi
    dt = apparatus.pulse_us / steps
    up = apparatus.relaxation_rate * apparatus.bath_excited
    down = apparatus.relaxation_rate - up
    transverse = apparatus.relaxation_rate / 2 + apparatus.dephasing_rate

    def forward(t, state):
        g, k, e = state
        omega = apparatus.omega(t, angle)
        de = omega * k + up * g - down * e
        return -de, omega * (g - e) / 2 - transverse * k, de

    def backward(t, effect):
        g, k, e = effect
        omega = apparatus.omega(t, angle)
        # Integrating with a negative physical time step requires -L^T.
        return (
            up * (g - e) - omega * k / 2,
            omega * (g - e) + transverse * k,
            down * (e - g) + omega * k / 2,
        )

    rho = (1 - apparatus.initial_excited, 0, apparatus.initial_excited)
    midpoints = []
    for i in range(steps):
        mid = rk4(rho, dt / 2, forward, i * dt)
        midpoints.append(mid)
        rho = rk4(mid, dt / 2, forward, (i + 0.5) * dt)
    terminal = effects(apparatus)
    flux = []
    for i in reversed(range(steps)):
        mid = [rk4(v, -dt / 2, backward, (i + 1) * dt) for v in terminal]
        t = (i + 0.5) * dt
        terminal = [rk4(v, -dt / 2, backward, t) for v in mid]
        rho = midpoints[i]
        _, k, e = rho
        omega = apparatus.omega(t, angle)
        excess = (apparatus.line_rate * e - omega * k, -omega * e / 2, 0.0)
        incident = omega**2 / (4 * apparatus.line_rate)
        flux.append(
            tuple((incident + dot(v, excess) / dot(v, rho)) / 1000 for v in mid)
        )
    return tuple(reversed(flux))


def sample(trace, time_ns):
    """Linear interpolation between the numerical bin centers on the 400 ns record."""
    x = time_ns * len(trace) / (1000 * CAL.pulse_us) - 0.5
    if not 0 <= x < len(trace) - 1:
        raise ValueError("Time outside the supported bin centers")
    i = int(x)
    return tuple(
        a + (x - i) * (b - a) for a, b in zip(trace[i], trace[i + 1], strict=True)
    )
