"""Finite skew hopping on an exposed annulus with an integer error budget."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt

from gravity.spherical_collapse.exterior.interval import I

from .transport import rail_speed

SCALE = 1 << 70
DURATION = F(3, 20)
DEGREE = 12


@dataclass(frozen=True)
class Packet:
    probability: I
    norm: I
    relative_state_error: F


def packet_record(divisions, rail, staggered, point=False, slots=None):
    if not isinstance(divisions, int) or divisions < 80 or divisions % 40:
        raise ValueError(
            "Use a multiple of 40 with at least 80 cells per source radius."
        )
    if slots is not None and (not isinstance(slots, int) or slots < 1):
        raise ValueError("A finite port bank needs a positive integer capacity.")
    first, last = ceil(F(45, 100) * divisions), floor(F(155, 100) * divisions)
    indices = range(first, last + 1)
    steps = ceil(6 * DURATION * divisions)
    stride = DURATION * divisions / (2 * steps)
    bonds = []
    for j in indices[:-1]:
        radius = F(2 * j + 1, 2 * divisions)
        load = 1 / radius
        if slots:
            count = round(slots * load)
            if count > 3 * slots:
                raise ValueError("More than three port banks would be needed.")
            load = F(count, slots)
        exact = rail_speed(I(load).sqrt(), rail, False) * stride
        value = floor((exact.low + exact.high) * SCALE / 2)
        assert max(
            abs(exact.low - F(value, SCALE)), abs(exact.high - F(value, SCALE))
        ) < F(2, SCALE)
        bonds.append(value)
    assert 4 * max(map(abs, bonds)) <= SCALE  # ||dt A|| <= 1/2
    left, right = [0, *bonds], [*bonds, 0]
    state = []
    for j in indices:
        x = (F(j, divisions) - F(7, 8)) / F(2, 25)
        amplitude = max(0, 1 - x * x) ** 4 if not point else int(x == 0)
        state.append(round(SCALE * amplitude) * (-1 if staggered and j % 2 else 1))
    start = sum(a * a for a in state)
    remainder = F(1, 2 ** (DEGREE + 1) * factorial(DEGREE + 1))
    # Integer-vector errors vs the exact unitary: Taylor tail, bond rounding,
    # and at most one Euclidean component unit per term after summing its recurrence.
    local_round = DEGREE * (isqrt(len(state)) + 1)
    error = F(0)
    for _ in range(steps):
        error += (isqrt(sum(a * a for a in state)) + 1) * (
            remainder + F(4, SCALE)
        ) + local_round
        term = state
        accum = state.copy()
        for k in range(1, DEGREE + 1):
            divisor = SCALE * k
            term = [
                (a * l - b * r + divisor // 2) // divisor
                for a, b, l, r in zip(
                    left, right, [0, *term[:-1]], [*term[1:], 0], strict=True
                )
            ]
            accum = [a + b for a, b in zip(accum, term, strict=True)]
        state = accum
    normalized_error = error / isqrt(start)

    def probability(values):
        norm = I(F(sum(a * a for a in values), start)).sqrt()
        return I(
            max(0, norm.low - normalized_error) ** 2,
            (norm.high + normalized_error) ** 2,
        )

    return Packet(
        probability(state[divisions - first + 1 :]),
        probability(state),
        normalized_error,
    )
