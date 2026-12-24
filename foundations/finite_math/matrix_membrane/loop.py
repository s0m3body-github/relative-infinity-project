"""Resolved squared commutators on the three links of the Roushan flux loop."""

from fractions import Fraction as F
from functools import cache, reduce
from math import factorial

from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.hajduch_electron_current import ONE, add, conj, mul, norm
from simulator.local import ZERO, pi_interval


def dot(row, vector):
    return reduce(add, (mul(a, b) for a, b in zip(row, vector, strict=True)), ZERO)


def link_square(left, right):
    endpoints = (left, right)
    return [[mul(a, conj(b)) for b in endpoints] for a in endpoints]


def connected_link(left, right):
    """Two-ended positive square minus the squares with each terminal acting alone."""
    joint = link_square(left, right)
    joint[0][0] = add(joint[0][0], (-norm(left), 0))
    joint[1][1] = add(joint[1][1], (-norm(right), 0))
    return joint


def link_generator(phase, *, closing_link=True, connected=False):
    if phase not in (-1, 0, 1):
        raise ValueError("The archived fluxes are zero or one signed quarter turn.")
    flux = ONE if phase == 0 else (0, phase)
    links = [(0, 1, ONE, ONE), (1, 2, ONE, ONE)]
    if closing_link:
        links.append((0, 2, flux, ONE))
    h = [[ZERO for _ in range(3)] for _ in range(3)]
    for i, j, left, right in links:
        block = connected_link(left, right) if connected else link_square(left, right)
        for row, local_row in zip((i, j), block, strict=True):
            for col, value in zip((i, j), local_row, strict=True):
                h[row][col] = add(h[row][col], value)
    return h


def open_chain_generator(*, connected=False):
    """Integer site energies and hoppings of two real unit links, in units of J."""
    return [
        [int(re) for re, _ in row]
        for row in link_generator(0, closing_link=False, connected=connected)
    ]


@cache
def readout(time_ns, phase):
    h = link_generator(phase, connected=True)
    cycles = F(2, 1000) * rational(time_ns)
    lo, hi = pi_interval(60)
    grid = 2**56
    x = F(round(cycles * (lo + hi) * grid), grid)
    angle_error = max(abs(x - 2 * cycles * p) for p in (lo, hi))
    state = [ONE, ZERO, ZERO]
    degree = 46
    for k in reversed(range(1, degree + 1)):
        applied = [dot(row, state) for row in h]
        state = [
            (int(i == 0) + x * im / k, -x * re / k)
            for i, (re, im) in enumerate(applied)
        ]
    # Spectral norm <= 2 from the row sums. The contrast operator has norm one.
    error = 2 * angle_error + (2 * abs(x)) ** (degree + 1) / factorial(degree + 1)
    return norm(state[2]) - norm(state[1]), error * (2 + error)


if __name__ == "__main__":
    from simulator.evidence import triangle_circulation

    for label, model in (
        ("controlled phases", readout),
        ("erased phases", lambda t, p: readout(t, 0)),
    ):
        report = triangle_circulation(model)
        print(label, report["status"], report["metrics"])
        for p in report["comparison"]["points"]:
            print(
                p["setting"],
                p["observed"],
                p["hajduch"],
                p["standard"],
                p["hajduch_minus_observed"],
                p["standard_minus_observed"],
                p["hajduch_minus_standard"],
            )
