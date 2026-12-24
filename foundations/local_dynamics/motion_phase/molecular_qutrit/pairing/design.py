"""Evaluate how much prospective pump/probe readings would constrain the remaining A."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from .bounds import Pairings
from .probe import kernels, mass
from .indistinguishable import freeze_cross_echo
from ..broadening.study import write


def run(obj, grid):
    settings = obj["settings"]
    n = settings["bins"]
    response = np.load(grid / (settings["schedule"] + ".npz"))["response"][0, 1]
    shapes = [
        (r, k.ravel())
        for r, k in kernels(n, np.linspace(-1, 1, 9))
        if r["protocol"] == "selective pi pulse"
    ]
    probes = np.array([k for _, k in shapes])
    masses = [mass(obj["witnesses"][s]).ravel() for s in ("plus", "minus")]
    central = [
        j
        for j, (r, _) in enumerate(shapes)
        if max(abs(r["pump_MHz"]), abs(r["probe_MHz"])) <= 0.5
    ]
    i = central[int(np.argmax(abs(probes[central] @ (masses[0] - masses[1]))))]
    masks = [
        ("none", []),
        ("one", [i]),
        ("25 settings", central),
        ("81 settings", list(range(len(probes)))),
    ]
    target = response.reshape(34, -1)
    old = np.delete(target, 28, axis=0)
    # Both deposited witnesses give these 33 readings to numerical accuracy.
    shared = old @ masses[0]
    rows = []
    for name, ids in masks:
        for index, label in enumerate(("plus", "minus")):
            for precision in [0.0] if not ids else [0.0, 0.01]:
                lp = Pairings(n, response, 0)
                freeze_cross_echo(lp)
                lp.eq = sparse.vstack([lp.eq, old], format="csr")
                lp.rhs = np.r_[lp.rhs, shared]
                if ids:
                    q = probes[ids]
                    proposed = q @ masses[index]
                    ub = np.r_[q, -q]
                    limit = np.r_[proposed + precision, -proposed + precision]
                else:
                    ub = np.zeros((1, n * n))
                    limit = np.zeros(1)
                f = target[28] - target[33]
                low = lp.solve(f, ub, limit)
                high = lp.solve(-f, ub, limit)
                if low is None or high is None:
                    raise AssertionError("Construction is a feasible witness")
                rows.append(
                    dict(
                        scan=name,
                        source=label,
                        absolute_tolerance=precision,
                        min_gap=low.fun,
                        max_gap=-high.fun,
                    )
                )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--pair", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    write(args.out, run(json.loads(args.pair.read_text()), args.grid))
