"""Finite enclosures of the driven spin-1 population at consecutive time steps."""

from fractions import Fraction as Q
from functools import lru_cache

from gravity.static_fields.finite_gravity import rational
from simulator.local import pi_interval


def derivative(v, drive, axial, decay):
    a, b, c, d, e = v
    return (
        2 * drive * c,
        -2 * drive * c - 2 * axial * e - decay * (a + 2 * b),
        drive * (b - a) - axial * d - decay * c / 2,
        drive * e + axial * c - decay * d / 2,
        -drive * d + axial * (a + 2 * b) - 2 * decay * e,
    )


def evolve(state, drive, axial, offset, decay):
    """Eight trace-free Hermitian coordinates, time scaled by 2 pi."""
    a, b, c, d, e, u, v, w = state
    da, db, dc, dd, de = derivative((a, b, c, d, e), drive, axial, decay)
    return (
        da,
        db,
        dc - offset * u,
        dd - offset * v,
        de,
        -axial * v - decay * u / 2 + offset * c,
        drive * w + axial * u - decay * v / 2 + offset * d,
        -drive * v,
    )


def step_columns(drive, axial, decay, scale, degree, *, offset=0):
    dimension = 8 if offset else 5

    def generator(term):
        if offset:
            return evolve(term, drive, axial, offset, decay)
        return derivative(term, drive, axial, decay)

    columns = []
    for j in range(dimension):
        term = tuple(Q(i == j) for i in range(dimension))
        total = list(term)
        for k in range(1, degree + 1):
            term = tuple(x * scale / k for x in generator(term))
            total = [x + y for x, y in zip(total, term)]
        columns.append(total)
    return list(zip(*columns))


@lru_cache(maxsize=32, typed=True)
def intervals(
    drive,
    field,
    hyperfine,
    decay,
    *,
    offset=0,
    step=Q(1, 125),
    steps=100,
    width=Q(1, 10**8),
):
    drive, field, hyperfine, decay, step, width, offset = map(
        rational, (drive, field, hyperfine, decay, step, width, offset)
    )
    if not isinstance(steps, int) or steps < 1 or width <= 0 or step <= 0 or decay < 0:
        raise ValueError(
            "Positive step, step count and width, and nonnegative dephasing required"
        )
    target = min(width, Q(1, 4))
    # Frobenius operator norm of the generator without 2 pi.
    norm = 2 * (abs(drive) + abs(field) + abs(hyperfine) + decay) + abs(offset)
    bits = 16
    while True:
        lo, hi = pi_interval(bits)
        grid = 1 << bits
        pi_mid = Q(round((lo + hi) * grid / 2), grid)
        angular_error = 2 * step * norm * max(abs(pi_mid - lo), abs(pi_mid - hi))
        if steps * (2 * angular_error + Q(4, grid)) <= target / 4:
            break
        bits *= 2
    z = 2 * abs(pi_mid) * step * norm
    degree, term = 0, z
    while (
        z / (degree + 2) > Q(1, 2)
        or 2 * steps * (2 * (2 * term + angular_error) + Q(4, grid)) > target
    ):
        degree += 1
        term *= z / (degree + 1)
    per_step = 2 * (2 * term + angular_error) + Q(4, grid)
    predicted = [Q(0) for _ in range(steps)]
    for n in (-1, 0, 1):
        matrix = step_columns(
            drive,
            field + n * hyperfine,
            decay,
            2 * pi_mid * step,
            degree,
            offset=offset,
        )
        state = (Q(2, 3), Q(-1, 3), Q(0), Q(0), Q(0))
        if offset:
            state += (Q(0), Q(0), Q(0))
        for t in range(steps):
            state = tuple(
                Q(round(grid * sum(x * y for x, y in zip(row, state))), grid)
                for row in matrix
            )
            predicted[t] += (Q(2, 3) - state[0]) / 3
    return [
        (v - (i + 1) * per_step, v + (i + 1) * per_step)
        for i, v in enumerate(predicted)
    ]
