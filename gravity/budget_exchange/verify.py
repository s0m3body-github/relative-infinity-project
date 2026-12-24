"""Separate complex assembly and tensor checks for the exact stationary response."""

import argparse
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from gravity.spatial_cell_test.cell import full_operator, interpolation
from gravity.vacuum_wave.mesh import Patch

from .field import COMP, HERE, expected, face_load


def test_response(out):
    result = json.loads((out / "response_polynomials.json").read_text())

    def values(coeff):
        return [float(F(v)) for v in coeff]

    for t, axis in product((1, -1), (1, 2, 3)):
        data = result[f"{t}/{axis}"]
        exact_load, _, dual = face_load(t, axis)
        load = np.array([[float(x) for x in row] for row in exact_load.table()])
        patch = Patch(t, time_scale=0.5)
        for theta in (0.019, 0.29, 1.7, 2.9):
            z = np.exp(1j * theta)
            phases = [1, 1, 1]
            phases[axis - 1] = z
            edge = np.vstack((np.eye(6), interpolation(phases)))
            lift = block_diag(edge, np.eye(8), edge) @ np.vstack(
                (np.eye(14), np.eye(6, 14))
            )
            full = lift.conj().T @ full_operator(patch, phases) @ lift
            state = np.linalg.pinv(full, hermitian=True, rcond=1e-12) @ load.T
            assert np.max(abs(full @ state - load.T)) < 1e-8
            direct = -float(dual) * (2 - z - 1 / z) / 8 * load @ state
            poly = np.polynomial.polynomial.polyval
            den = poly(z - 1, values(data["denominator"]))
            got = np.array(
                [poly(z - 1, values(p)) / den for p in data["numerators_row_major"]]
            ).reshape(6, 6)
            singular = np.linalg.svd(full, compute_uv=False)
            assert singular[10] < 1e-12 * singular[0]
            rounding = 100 * np.finfo(float).eps * singular[0] / singular[9]
            assert np.max(abs(got - direct)) < max(1e-11, rounding)


def matter_checks():
    metric = np.diag([-1, 1, 1]).astype(object)
    K = [[expected(i, j, metric) for j in range(6)] for i in range(6)]
    vectors = [
        (F(1), F(0), F(0)),
        (F(5, 4), F(3, 4), F(0)),
        (F(5, 3), F(0), F(4, 3)),
        (F(5, 4), F(-3, 4), F(0)),
    ]

    def pack(u):
        return [u[a] * u[b] * (1 if a == b else 2) for a, b in COMP]

    def boost(u):
        t, x, y = u
        return ((5 * t - 3 * x) / 4, (5 * x - 3 * t) / 4, y)

    def dot(u, v):
        return -u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    def exchange(u, v):
        return sum(
            x * K[i][j] * y
            for i, x in enumerate(pack(u))
            for j, y in enumerate(pack(v))
        )

    for u in vectors:
        for v in vectors:
            assert dot(u, u) == dot(v, v) == -1
            assert (
                exchange(u, v) == 2 * dot(u, v) ** 2 - 1 == exchange(boost(u), boost(v))
            )
    a, b = (F(1), F(1), F(0)), (F(1), F(-1), F(0))
    assert exchange(a, a) == 0 and exchange(a, b) == 8
    print(
        "Complex stationary solves and common-boost, massive and null tensor checks passed."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    test_response(p.parse_args().out)
    matter_checks()
