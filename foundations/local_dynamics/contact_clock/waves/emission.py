"""A retarded sheet of interconverting counterstreams and two freely falling arms.

Natural units are used in the integrations. physical_coefficient multiplies
8 pi G Sigma T/c in the differential delay divided by 2T. Sigma is particle
rest mass per sheet area in the apparatus chart and T is an empty one-way time.
"""

from fractions import Fraction as Q

from gravity.static_fields.finite_gravity import rational
from gravity.vacuum_wave.interferometer import integrate, pulse_rate

from ..recoil.pair import weight
from .port import delayed

STREAM_SPEED = Q(3, 5)
STREAM_GAMMA = Q(5, 4)


def _contrast(nx, ny):
    nx, ny = map(rational, (nx, ny))
    if min(nx, ny) < 0 or nx + ny <= 0:
        raise ValueError("The sheet needs nonnegative opposite-pair populations")
    return (nx - ny) / (nx + ny)


def shear(nx, ny):
    """Diagonal stress contrast xx=-yy, in units of Sigma c^2."""
    return STREAM_GAMMA * STREAM_SPEED**2 * _contrast(nx, ny) / 2


def stream_work(nx, ny, arm, probe_speed, interaction="relative"):
    """Read the balanced-source anisotropy from four *timelike* material vertices.

    The constant-total quiet sheet is subtracted. Remove gamma_p^2 beta_p^2
    from the proper-time probe work, leaving its unique quadratic directional part.
    """
    x, y = map(rational, arm)
    p = rational(probe_speed)
    if x * x + y * y != 1 or not 0 < p < 1:
        raise ValueError("Use a transverse unit arm and a moving timelike test")
    probe = (p * x, p * y, 0)
    b = STREAM_SPEED
    along_x = weight((b, 0, 0), probe, interaction) + weight(
        (-b, 0, 0), probe, interaction
    )
    along_y = weight((0, b, 0), probe, interaction) + weight(
        (0, -b, 0), probe, interaction
    )
    return (
        _contrast(nx, ny)
        * (along_x - along_y)
        * (1 - p * p)
        / (4 * STREAM_GAMMA * p * p)
    )


def shot(arm, source="switch", reflection=1, interaction="relative"):
    """One finite gate from a specified source, with zero incoming free wave."""
    if source not in ("switch", "smooth"):
        raise ValueError("Choose the eight-pair switch or the smooth redistribution")
    # A full x/y exchange calibrates the mass/area normalization of the retarded source.
    projected = stream_work(1, 0, arm, Q(1, 3), interaction) / 2

    def incident_rate(index, time):
        if source == "smooth":
            return projected * pulse_rate(time) / 4
        return projected * (Q(1, 2) if index == 0 else Q(-1, 2))

    def rate(index, time):
        return delayed(incident_rate, index, time, reflection)

    middle = integrate(lambda t: rate(0, t), 0, 1)

    def strain(index, t):
        return (middle if index else 0) + integrate(lambda s: rate(index, s), index, t)

    mean = (
        sum(integrate(lambda t, index=j: strain(index, t), j, j + 1) for j in (0, 1))
        / 2
    )
    # In a transverse chart with moving mirrors use the endpoint and light terms.
    travel = (
        integrate(lambda t: (2 - t) * rate(1, t), 1, 2)
        - integrate(lambda t: t * rate(0, t), 0, 1)
    ) / 2
    scale = shear(6, 2) / 2  # independent of the interaction, waveform or selected arm
    return {
        "physical_coefficient": mean,
        "normalized": mean / scale,
        # At reception s=1 the same two-leg path includes one earlier quiet leg.
        "early_reception": integrate(lambda t: strain(0, t), 0, 1) / (2 * scale),
        "moving_chart": (middle + travel) / scale,
        "mirror_term": middle / scale,
        "light_term": travel / scale,
    }


def reached_edge(height, radius, arm_length, gate_duration):
    """Whether an edge can enter a past light cone; lengths are light times, c=1."""
    z, r, l, t = map(rational, (height, radius, arm_length, gate_duration))
    if min(z, r, l, t) <= 0:
        raise ValueError("Positive geometry and gate duration required")
    return r <= l or (r - l) ** 2 <= (z + t) ** 2 - z * z


def cut_check(cells_per_arm):
    """Outgoing characteristics shifted between adjacent planes at speed c.

    One side is represented explicitly; the other is its mirror. The source sends
    two intervals of unit strain derivative. Field work uses the canonical plane
    energy per area, in units of c^3 (peak strain rate)^2 T/(16 pi G).
    """
    n = cells_per_arm
    if type(n) is not int or n < 1:
        raise ValueError("Use a positive number of cells per empty arm time")
    grid = [0] * (4 * n)
    emitted = escaped = crossing = 0
    received = []
    for step in range(6 * n):
        value = int(step < n) - int(n <= step < 2 * n)
        emitted += value**2
        escaped += grid[-1] ** 2
        crossing += grid[2 * n - 1] ** 2
        if 3 * n <= step < 5 * n:
            received.append(grid[3 * n - 1])
        grid = [value, *grid[:-1]]
        if emitted != escaped + sum(x * x for x in grid):
            raise ArithmeticError("Lost stored energy at a contact")
    height = area = Q(0)
    for value in received:
        next_height = height + Q(value, n)
        area += (height + next_height) / (2 * n)
        height = next_height
    return {
        "mean": area / 2,
        "energy_per_side": Q(escaped, n),
        "cut_energy": Q(crossing, n),
        "counterpropagating_momenta": (Q(escaped, n), -Q(escaped, n)),
    }


def counted_smooth(arm, steps, pairs, reflection=1):
    """Round the smooth orientation populations on a physical, finite event schedule."""
    if any(type(n) is not int or n < 1 for n in (steps, pairs)):
        raise ValueError("Use positive integer time resolution and opposite-pair count")
    q = []
    for j in range(2 * steps):
        t = Q(2 * j + 1, 2 * steps)
        nx = (pairs * (1 + pulse_rate(t) / 4) / 2 + Q(1, 2)) // 1
        q.append(_contrast(nx, pairs - nx))
    r = rational(reflection)
    if not -1 < r <= 1:
        raise ValueError("The calibrated port requires -1 < r <= 1")
    total = Q(0)
    for j, x in enumerate(q):
        output = r * x + ((1 - r * r) * q[j - steps] if j >= steps else 0)
        total += (2 - Q(2 * j + 1, 2 * steps)) * output / steps
    d = stream_work(1, 0, arm, Q(2, 7)) / (2 * shear(1, 0))
    bound = abs(d) * (abs(r) + 1 - r * r) * (Q(105, 16 * steps) + Q(4, pairs))
    return 2 * d * total, bound
