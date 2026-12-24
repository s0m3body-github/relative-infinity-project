"""Vary the reciprocal collision operator while fixing its 100 eV calibration."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache, lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from .backward_comparison import intervals
from .matrix_search import Detector
from .phase_memory import reference_mask
from .shape_beams import start_point
from .withheld_wave import FREE, search
from .satellite_hydrogen import packet


LAWS = ("speed", "inverse-speed", "energy", "saturated")
FAMILIES = ("singlet-p", "fixed-singlet-p", "singlet-p-d", "all")


def fraction(law, energy):
    """Interpolate a common matrix increment at 50 eV in four coordinates."""

    def coordinate(e):
        x = np.sqrt(e / 100)
        return {
            "speed": x - 1,
            "inverse-speed": 1 / x - 1,
            "energy": e / 100 - 1,
            "saturated": (x - 1) / (x + 1),
        }[law]

    return coordinate(energy) / coordinate(50)


def coefficients(law, energy, delta):
    return start_point("calibration", "constant") + fraction(law, energy) * np.asarray(
        delta
    )


def power_fraction(power, energy):
    p = np.asarray(power)
    x = np.log(energy / 100)
    # Use expm1 near the logarithmic limit.
    safe = np.where(p == 0, 1.0, p)
    return np.where(
        p == 0, x / np.log(0.5), np.expm1(safe * x) / np.expm1(safe * np.log(0.5))
    )


class Training:
    def __init__(self, root, law):
        self.initial = np.zeros(11)
        self.anchor = start_point("calibration", "constant")
        self.detectors = []
        rows = []
        for model, energy in product(("34", "36"), (16.5, 30, 50)):
            data = packet(model, energy, root)
            mask = reference_mask(data["rows"])
            selected = [r for r, keep in zip(data["rows"], mask, strict=True) if keep]
            self.detectors.append(
                (energy, fraction(law, energy), Detector(data, selected))
            )
            rows.extend(selected)
        self.obs = np.array([r["data"]["observed"] for r in rows])
        lo, hi = intervals(rows)
        self.above, self.below = hi - self.obs, self.obs - lo

    def residual(self, vectors, powers=None):
        y = np.hstack(
            [
                d.predict(
                    "spin-matrix",
                    self.anchor
                    + vectors
                    * (f if powers is None else power_fraction(powers, e)[:, None]),
                )
                for e, f, d in self.detectors
            ]
        )
        diff = y - self.obs
        return diff / np.where(diff >= 0, self.above, self.below)


@cache
def training(root, law):
    return Training(root, law)


def fit(job):
    root, law, family, cap, seed, power = job
    train = training(root, law)
    trial = search(train, family, cap, seed, power)
    return dict(
        law=law,
        family=family,
        cap=cap,
        power=power,
        seed=seed,
        loss=trial["score"],
        passes=trial["passes"],
        total=len(train.obs),
        delta=trial["strengths"],
    )


def jobs(root, shard, power, repeats):
    # Pair scrambles between laws. Each machine tests each law on distinct seeds.
    for i, law, family, cap in product(
        range(shard, repeats, 2), LAWS, FAMILIES, (2, 8)
    ):
        yield root, law, family, cap, 12612000 + i, power


def refine(args):
    """Direct minimax refinement, with and without a free energy exponent."""
    root, old, variable = args
    train = training(root, old["law"])
    cols = list(FREE[old["family"]])
    initial = np.array(old["delta"])[cols]
    limits = [(-old["cap"], old["cap"])] * len(cols)
    if variable:
        power = {"speed": 0.5, "inverse-speed": -0.5, "energy": 1.0, "saturated": 0.0}[
            old["law"]
        ]
        initial = np.r_[initial, power]
        limits.append((-1.0, 2.5))
    eye = np.eye(len(initial))
    expand = np.eye(11)[cols]

    def residual(batch):
        return train.residual(
            batch[:, : len(cols)] @ expand, batch[:, -1] if variable else None
        )

    @lru_cache(maxsize=1)
    def constraints(key):
        x = np.array(key)
        p = x[:-1]
        h = 1e-6
        y = residual(np.vstack((p, p + h * eye, p - h * eye)))
        jac = ((y[1 : 1 + len(p)] - y[1 + len(p) :]) / (2 * h)).T
        return (
            np.r_[x[-1] - y[0], x[-1] + y[0]],
            np.column_stack((np.vstack((-jac, jac)), np.ones(2 * y.shape[1]))),
        )

    cons = dict(
        type="ineq",
        fun=lambda x: constraints(tuple(x))[0],
        jac=lambda x: constraints(tuple(x))[1],
    )
    start = np.r_[initial, np.max(abs(residual(initial[None])))]
    opt = minimize(
        lambda x: x[-1],
        start,
        jac=lambda x: np.eye(len(x))[-1],
        method="SLSQP",
        constraints=cons,
        bounds=limits + [(0.0, None)],
        options=dict(maxiter=240, ftol=1e-9),
    )
    # The optimizer may stop early. Re-score actual predictions at both points.
    points = np.vstack((initial, opt.x[:-1]))
    y = residual(points)
    i = int(np.argmin(np.max(abs(y), axis=1)))
    return dict(
        old,
        loss=float(max(abs(y[i]))),
        delta=(points[i, : len(cols)] @ expand).tolist(),
        exponent=float(points[i, -1]) if variable else None,
        passes=int(sum(abs(y[i]) <= 1)),
        iterations=opt.nit,
        status=opt.status,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("shard", type=int, choices=(0, 1))
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--power", type=int, default=17)
    parser.add_argument("--repeats", type=int, default=8)
    parser.add_argument("--refine", type=Path)
    args = parser.parse_args()
    tasks = jobs(args.inputs, args.shard, args.power, args.repeats)
    if args.refine:
        records = [json.loads(line) for line in args.refine.read_bytes().splitlines()]
        if [
            (r["law"], r["family"], r["cap"], r["seed"], r["power"]) for r in records
        ] != [job[1:] for job in tasks]:
            raise ValueError("Missing or repeated training search")
        tasks = (
            (args.inputs, r, variable) for r in records for variable in (False, True)
        )
    with args.output.open("x") as stream, ProcessPoolExecutor(args.workers) as pool:
        for item in pool.map(refine if args.refine else fit, tasks):
            print(json.dumps(item, allow_nan=False), file=stream, flush=True)


if __name__ == "__main__":
    main()
