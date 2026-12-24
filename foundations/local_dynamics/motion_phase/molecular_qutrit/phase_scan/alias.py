"""Fit on physical phases separated from both zero and its half-turn equivalent."""

import argparse
from math import pi
from pathlib import Path
import numpy as np
from .scans import parity_readings, write, wrap


def dual_guard(panel):
    points = parity_readings(panel)
    train = np.array(
        [min(abs(wrap(r.t)), abs(wrap(2 * r.t))) >= pi / 3 for r in points]
    )
    y = np.array([r.y for r in points])
    angle = np.array([r.t for r in points])
    out = [
        dict(
            panel=panel,
            phase_rad=r.t,
            role="control" if ok else "held",
            centre=abs(wrap(r.t)) < pi / 3,
            observed=r.y,
            standard=r.simulation,
            standard_minus_observed=r.simulation - r.y,
        )
        for r, ok in zip(points, train)
    ]
    for name, harmonics in [("first", [1]), ("second", [2]), ("both", [1, 2])]:
        basis = [np.ones(len(angle))]
        for k in harmonics:
            basis.extend((np.cos(k * angle), np.sin(k * angle)))
        x = np.column_stack(basis)
        if np.linalg.matrix_rank(x[train]) != len(basis):
            raise ValueError("Phase design is singular")
        hat = x @ np.linalg.pinv(x[train])
        pred = hat @ y[train]
        for r, v, row in zip(out, pred, hat):
            r[name] = v
            r[name + "_minus_observed"] = v - r["observed"]
            r[name + "_noise_gain"] = np.linalg.norm(row)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    write(arg.out, dual_guard("e") + dual_guard("f"))
