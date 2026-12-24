"""Coherent two-port exchange and the first moment of a timed sequence of photon recoils."""

from cmath import exp
from math import cos, fsum, isfinite, pi, sin

from .. import phase


def pulse(state, area, optical_phase):
    """Local resonant exchange on |p> and |p+2 hbar k>, in a rotating frame."""
    a, b = state
    c, s = cos(area / 2), -1j * sin(area / 2)
    e = exp(1j * optical_phase)
    return c * a + s * e.conjugate() * b, s * e * a + c * b


def recoil_change(before, after):
    """Change in mean momentum in single-photon recoil units for a Bragg link."""
    return 2 * (abs(after[1]) ** 2 - abs(before[1]) ** 2)


def phase_step(time_us, jump, *, shift_us=0.0):
    """Cheinet three-pulse transition probability difference, divided by jump/2."""
    if not isfinite(jump) or jump == 0:
        raise ValueError("Supply the finite nonzero experimental phase step.")
    time_us -= shift_us
    state = (1.0 + 0j, 0j)
    for start, duration, phi in (
        (-5010.0, 20.0, 0.0),
        (-20.0, 40.0, 0.0),
        (4990.0, 20.0, pi / 2),
    ):
        before = min(duration, max(0.0, time_us - start))
        state = pulse(state, pi * before / 40, phi)
        state = pulse(state, pi * (duration - before) / 40, phi + jump)
    return 2 * (abs(state[1]) ** 2 - 0.5) / jump


def braking(start_m, read_s, upper_s, lower_s):
    """110 incoming recoils, followed by 27 transfers on each cloud before the splitter."""
    if len(upper_s) != 27 or len(lower_s) != 27:
        raise ValueError(
            "The preparation gives 27 two-recoil braking transfers per cloud."
        )
    times = (*upper_s, *lower_s)
    if not isfinite(read_s) or read_s < 0 or any(not 0 <= t <= read_s for t in times):
        raise ValueError("Every braking transition must occur before the splitter.")
    distance = 110 * read_s - 2 * fsum(read_s - t for t in times)
    return start_m + phase.RECOIL * distance, (110 - 2 * len(times)) * phase.RECOIL


def sequence(order, spacing):
    """Time, upper and lower kicks in single recoils, for paths ending in the slow port."""
    if (
        type(order) is not int
        or order < 2
        or order % 2
        or not isfinite(spacing)
        or spacing < 0
    ):
        raise ValueError("Use an even positive order and finite nonnegative spacing.")
    m = order // 2 - 1
    if 2 * m * spacing >= phase.T:
        raise ValueError("The splitter and mirror trains overlap.")
    kicks = [(0.0, 2, 0)]
    for i in range(1, m + 1):
        kicks.extend(
            (
                (i * spacing, 2, 0),
                (phase.T - i * spacing, -2, 0),
                (phase.T + i * spacing, 0, 2),
                (2 * phase.T - i * spacing, 0, -2),
            )
        )
    kicks.extend(((phase.T, -2, 2), (2 * phase.T, 0, -2)))
    return sorted(kicks)


def displacements(kicks, t):
    return tuple(
        phase.RECOIL * fsum(event[i] * max(0.0, t - event[0]) for event in kicks)
        for i in (1, 2)
    )
