"""Verify physical states against every native echo from both refocused routes."""

import csv
from fractions import Fraction as F
from pathlib import Path
from statistics import mean, variance

from gravity.static_fields.compare_static_gravity import root_bounds
from .records import PAIRS, STATES, calibrated, folder
from .uncertainty import psd

TABLE = Path(__file__).with_name("witnesses.csv")
PARAMETERS = ("p0", "p2", "re01", "im01", "re02", "im02", "re12", "im12")


def logical(x):
    p0, p2 = x[:2]
    return (p0, 1 - p0 - p2, p2), {
        pair: (x[2 + 2 * i], x[3 + 2 * i]) for i, pair in enumerate(PAIRS)
    }


def native(x, route):
    p, z = logical(x)
    a, b, c = z[0, 1], z[0, 2], z[1, 2]
    if route == "A":
        return {
            "0011": p[1] - p[0],
            "1122": p[0] - p[2],
            "0110_Re": 2 * a[0],
            "0110_Im": -2 * a[1],
            "1221_Re": -2 * b[1],
            "1221_Im": 2 * b[0],
        }
    return {
        "0011": p[0] - p[2],
        "1122": p[2] - p[1],
        "0110_Re": 2 * b[1],
        "0110_Im": -2 * b[0],
        "1221_Re": 2 * c[0],
        "1221_Im": -2 * c[1],
    }


def verify(rows, state, x):
    if not psd(*logical(x)):
        raise ValueError(f"Unphysical witness for {state}")
    residual2 = []
    for route in ("A", "B"):
        pred = native(x, route)
        for k, v in rows[folder(state, route)].items():
            residual2.append((mean(v) - pred[k]) ** 2 * len(v) / variance(v))
    return root_bounds(max(residual2), 10**8)[1]


def lower_bound(rows, state):
    """Five exact echo relations that every common prepared state must obey."""
    a, b = (rows[folder(state, r)] for r in ("A", "B"))
    loops = [
        [(1, a["1122"]), (-1, b["0011"])],
        [(1, a["0011"]), (1, b["1122"]), (1, a["1122"])],
        [(1, a["0011"]), (1, b["1122"]), (1, b["0011"])],
        [(1, a["1221_Re"]), (1, b["0110_Re"])],
        [(1, a["1221_Im"]), (1, b["0110_Im"])],
    ]
    limits = []
    for loop in loops:
        residual = abs(sum(sign * mean(v) for sign, v in loop))
        width = sum(root_bounds(variance(v) / len(v), 10**10)[1] for _, v in loop)
        limits.append(residual / width)
    return max(limits)


def upper_bounds(rows):
    with TABLE.open() as stream:
        return {
            r["state"]: verify(rows, r["state"], [F(r[k]) for k in PARAMETERS])
            for r in csv.DictReader(stream)
        }


def generate(path):
    """Find candidate states in floats. Verification uses rational arithmetic."""
    import numpy as np
    from scipy.optimize import linprog, minimize

    rows = calibrated()
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("state", *PARAMETERS))
        for state in STATES:
            design, offset, mu, se = [], [], [], []
            for route in ("A", "B"):
                origin = native(np.zeros(8), route)
                columns = [native(e, route) for e in np.eye(8)]
                for k, v in rows[folder(state, route)].items():
                    design.append([column[k] - origin[k] for column in columns])
                    offset.append(origin[k])
                    mu.append(float(mean(v)))
                    se.append(float(variance(v) / len(v)) ** 0.5)
            M = np.array(design)
            m = np.array(mu) - offset
            d = np.array(se)
            A = np.column_stack((np.vstack((M, -M)), -np.tile(d, 2)))
            b = np.r_[m, -m]
            cost = np.r_[np.zeros(8), 1.0]
            lp = linprog(cost, A_ub=A, b_ub=b, bounds=[(None, None)] * 9)
            if not lp.success:
                raise RuntimeError(lp.message)

            def eigen_min(y):
                p, z = logical(y[:8])
                matrix = np.diag(p).astype(complex)
                for (i, j), v in z.items():
                    matrix[i, j] = complex(*v)
                    matrix[j, i] = matrix[i, j].conjugate()
                return np.linalg.eigvalsh(matrix)[0]

            y = lp.x
            if eigen_min(y) < 1e-6:
                result = minimize(
                    lambda v: v[-1],
                    y,
                    method="SLSQP",
                    constraints=[
                        {"type": "ineq", "fun": lambda v: b - A @ v},
                        {"type": "ineq", "fun": lambda v: eigen_min(v) - 1e-6},
                    ],
                    options={"maxiter": 500, "ftol": 1e-10},
                )
                y = result.x
            values = [f"{v:.8f}" for v in y[:8]]
            verify(rows, state, list(map(F, values)))
            writer.writerow((state, *values))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", type=Path)
    args = parser.parse_args()
    if args.generate:
        generate(args.generate)
    else:
        rows = calibrated()
        for state, bound in upper_bounds(rows).items():
            print(state, float(lower_bound(rows, state)), float(bound))
