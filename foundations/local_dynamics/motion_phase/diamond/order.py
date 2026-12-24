"""Exact lower bound on linear state dimension from the population derivatives."""

import json
from fractions import Fraction as Q
from pathlib import Path

from .finite import derivative

PRIME = 1009


def determinant_mod(matrix):
    rows = [
        [(x.numerator * pow(x.denominator, -1, PRIME)) % PRIME for x in row]
        for row in matrix
    ]
    determinant = 1
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            determinant = -determinant
        value = rows[i][i]
        determinant = (determinant * value) % PRIME
        inverse = pow(value, -1, PRIME)
        for j in range(i + 1, len(rows)):
            scale = rows[j][i] * inverse
            rows[j] = [(x - scale * y) % PRIME for x, y in zip(rows[j], rows[i])]
    return determinant


def certificate(params, nuclei):
    drive, field, offset, hyperfine, decay = map(Q, params)
    if offset != 0:
        raise ValueError("This certificate uses the resonant five-coordinate generator")
    size = 5 * len(nuclei)
    states = [(Q(2, 3), Q(-1, 3), Q(0), Q(0), Q(0)) for _ in nuclei]
    moments = []
    for _ in range(2 * size - 1):
        moments.append(sum(state[0] for state in states) / len(states))
        states = [
            derivative(state, drive, field + n * hyperfine, decay)
            for n, state in zip(nuclei, states)
        ]
    hankel = [moments[i : i + size] for i in range(size)]
    return determinant_mod(hankel)


if __name__ == "__main__":
    fixture = json.loads((Path(__file__).with_name("fixture.json")).read_text())
    for nuclei in [(-1,), (0,), (1,), (-1, 0, 1)]:
        print(nuclei, certificate(fixture["reduced_parameters"], nuclei))
