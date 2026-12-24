"""Exact checks of the gravitational source on a finite one-excitation path.

Run with python3 -m gravity.quantum_exchange.source_constraints. Matrix entries
use an arbitrary energy unit E*. All reported records are mathematical fixtures.
"""

import json
from fractions import Fraction
from itertools import combinations
from math import ceil, floor

from quantum.electron_current.hajduch_electron_current import (
    IMAG,
    ONE,
    add,
    conj,
    mul,
    norm,
    phase,
    rotate_bond,
    scale,
)
from simulator.local import ZERO


def chain(diagonal, bonds):
    n = len(diagonal)
    if n < 2 or len(bonds) != n - 1:
        raise ValueError("Supply one fewer bond than sites on a path of length >= 2")
    matrix = [[Fraction(0) for _ in diagonal] for _ in diagonal]
    for i, value in enumerate(diagonal):
        matrix[i][i] = Fraction(value)
    for i, value in enumerate(bonds):
        matrix[i][i + 1] = matrix[i + 1][i] = Fraction(value)
    return matrix


def product(a, b):
    return [
        [
            sum(x * y for x, y in zip(row, col, strict=True))
            for col in zip(*b, strict=True)
        ]
        for row in a
    ]


def commutator(a, b):
    ab, ba = product(a, b), product(b, a)
    return [
        [x - y for x, y in zip(row, col, strict=True)]
        for row, col in zip(ab, ba, strict=True)
    ]


def rank(rows):
    """Dimension of a rational row span by elimination with normalized pivots."""
    pivots = {}
    for row in rows:
        values = list(row)
        for i in range(len(values)):
            value = values[i]
            if not value:
                continue
            if i not in pivots:
                pivots[i] = [x / value for x in values]
                break
            values = [x - value * y for x, y in zip(values, pivots[i], strict=True)]
    return len(pivots)


def source_dimension(h, radius=1):
    """Real dimension for Hermitian sources, including imaginary bond terms."""
    n = len(h)
    if not 0 <= radius < n:
        raise ValueError("Require a matrix radius between zero and n-1")
    # With real H, symmetric real and antisymmetric imaginary parts decouple.
    dims = []
    for symmetry in (1, -1):
        positions = [(i, i) for i in range(n)] if symmetry == 1 else []
        positions += [(i, j) for i, j in combinations(range(n), 2) if j - i <= radius]
        residuals = []
        for i, j in positions:
            basis = [[Fraction(0)] * n for _ in range(n)]
            basis[j][i], basis[i][j] = symmetry, 1
            residuals.append([x for row in commutator(h, basis) for x in row])
        dims.append(len(positions) - rank(residuals))
    return sum(dims)


def apply_real(matrix, state):
    return [
        (
            sum(x * z[0] for x, z in zip(row, state, strict=True)),
            sum(x * z[1] for x, z in zip(row, state, strict=True)),
        )
        for row in matrix
    ]


def mean(matrix, state):
    acted = apply_real(matrix, state)
    terms = [mul(conj(x), y) for x, y in zip(state, acted, strict=True)]
    return sum(x for x, _ in terms), sum(y for _, y in terms)


def midpoint_step(h, state, duration):
    """Cayley step for the unit three-site path, h**3 = 2*h, duration in hbar/E*."""
    s = Fraction(duration) / 2
    factor = -2 * s / (1 + 2 * s**2)
    h_state = apply_real(h, state)
    h2_state = apply_real(h, h_state)
    return [
        add(z, scale(add(mul(IMAG, hz), scale(h2z, s)), factor))
        for z, hz, h2z in zip(state, h_state, h2_state, strict=True)
    ]


def endpoint_probability(steps):
    """Exact numerical record for a unit duration, and its analytic error ceiling."""
    if type(steps) is not int or steps < 1:
        raise ValueError("Use a positive integer number of steps")
    h = chain([0, 0, 0], [1, 1])
    state = [ONE, ZERO, ZERO]
    for _ in range(steps):
        state = midpoint_step(h, state, Fraction(1, steps))
    return norm(state[-1]), Fraction(9, 16 * steps**2)


def finite_events():
    """Compare two scheduled bonds with the closed path's implicit midpoint step."""
    h = chain([0, 0, 0], [1, 1])
    initial = [(Fraction(3, 5), 0), (Fraction(4, 5), 0), ZERO]
    scheduled = initial.copy()
    for i in (0, 1):
        rotate_bond(scheduled, i, i + 1, ONE, phase(Fraction(1, 2)))

    final = midpoint_step(h, initial, 1)
    mid = [
        scale(add(a, b), Fraction(1, 2)) for a, b in zip(initial, final, strict=True)
    ]
    assert final == [
        add(z, mul(conj(IMAG), hz))
        for z, hz in zip(initial, apply_real(h, mid), strict=True)
    ]
    assert sum(map(norm, final)) == sum(map(norm, scheduled)) == 1
    assert mean(h, final) == mean(h, initial)
    # Place half of each cut bond on each side. Check each side from its own
    # energy change and independently from its oriented midpoint current.
    transfers = []
    for mask in ([1, 0, 0], [0, 1, 1]):
        local = [
            [x * Fraction(mask[i] + mask[j], 2) for j, x in enumerate(row)]
            for i, row in enumerate(h)
        ]
        outgoing = mul(IMAG, mean(commutator(local, h), mid))
        change = mean(local, final)[0] - mean(local, initial)[0]
        assert outgoing == (-change, 0)
        transfers.append(outgoing[0])
    assert transfers[0] == -transfers[1] != 0
    endpoint = midpoint_step(h, [ONE, ZERO, ZERO], 1)[-1]
    assert endpoint[1] == 0
    return {
        "ordered_bonds_energy_change_over_Estar": mean(h, scheduled)[0]
        - mean(h, initial)[0],
        "midpoint_energy_change_over_Estar": mean(h, final)[0] - mean(h, initial)[0],
        "midpoint_left_outgoing_over_Estar": transfers[0],
        "midpoint_right_outgoing_over_Estar": transfers[1],
        "midpoint_end_to_end_amplitude": endpoint[0],
    }


def report():
    records = []
    for eta in (0, Fraction(1, 100), Fraction(1, 2), 1):
        h = chain([5, 5, 13, 19], [2, eta, 4])
        # Double only the target bond and preserve all diagonal coefficients.
        q = chain([5, 5, 13, 19], [4, eta, 4])
        records.append(
            {
                "connector_over_Estar": str(eta),
                "conserved_source_dimension": source_dimension(h),
                "doubled_target_commutator_13_over_Estar_squared": str(
                    commutator(h, q)[0][2]
                ),
            }
        )
    refinement = []
    for steps in (2, 8, 32):
        probability, error = endpoint_probability(steps)
        # Outward display rounding is separate from time-discretization error.
        refinement.append(
            {
                "steps": steps,
                "numerical_probability_in_billionths": [
                    floor(probability * 10**9),
                    ceil(probability * 10**9),
                ],
                "absolute_error_bound": str(error),
            }
        )
    return {
        "four_site_chain": records,
        "endpoint_refinement": refinement,
        "three_site_events": {k: str(v) for k, v in finite_events().items()},
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
