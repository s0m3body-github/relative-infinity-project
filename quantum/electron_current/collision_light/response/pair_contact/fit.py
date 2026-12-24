"""Fit the laboratory intensity calibration and enclose its minimum throughout the strength interval."""

import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from ... import generate
from .. import mixture
from ..spectral_target import reduce
from . import model

HERE = Path(__file__).parent
DATA = HERE / "data"


def fit(detector, rows, cells):
    observed, lo, hi = (
        np.array([r[k] for r in rows]) for k in ("observed", "lower", "upper")
    )
    below, above = observed - lo, hi - observed

    def loss(values):
        d = values - observed
        return np.sum((d / np.where(d < 0, below, above)) ** 2, axis=-1)

    def score(g):
        return float(loss(detector.roots([g])[0, :, 2] ** 2))

    edges = np.linspace(-1, 1, cells + 1)
    z = loss(detector.roots(edges)[:, :, 2] ** 2)
    trials = [(-1.0, float(z[0])), (1.0, float(z[-1]))]
    for i in np.flatnonzero((z[1:-1] <= z[:-2]) & (z[1:-1] <= z[2:])) + 1:
        sol = minimize_scalar(
            score,
            bounds=(edges[i - 1], edges[i + 1]),
            method="bounded",
            options={"xatol": 1e-14},
        )
        trials.append((float(sol.x), float(sol.fun)))
    chosen, value = min(trials, key=lambda t: t[1])
    direct = detector.roots([chosen])[0, :, 2]
    amp_error = detector.error(0)[:, 2]
    upper = (
        float(
            np.sum(
                np.maximum(
                    ((direct + amp_error) ** 2 - observed) / above,
                    (observed - np.maximum(0, direct - amp_error) ** 2) / below,
                )
                ** 2
            )
        )
        + 1e-10
    )
    # Bisect each surviving cell. The upper bound comes from one feasible point.
    left = edges[:-1]
    right = edges[1:]
    for _ in range(16):
        mid = (left + right) / 2
        half = (right[0] - left[0]) / 2
        centre = detector.roots(mid)[:, :, 2]
        margin = detector.error(half)[:, 2]
        vmin = np.maximum(0, centre - margin) ** 2
        vmax = (centre + margin) ** 2
        least = loss(np.clip(observed, vmin, vmax)) - 1e-10
        keep = least <= upper
        if not np.any(keep):
            raise ArithmeticError("The feasible training minimum disappeared")
        left, right, mid = left[keep], right[keep], mid[keep]
        if half < 2e-8:
            break
        left, right = np.ravel(np.column_stack((left, mid))), np.ravel(
            np.column_stack((mid, right))
        )
    return dict(
        cells=cells,
        strength=chosen,
        objective=value,
        objective_bounds=[float(min(least)), upper],
        minimizer_enclosure=[float(min(left)), float(max(right))],
        extrema=trials,
        signed_bars=[
            mixture.signed_error(float(v), r)
            for v, r in zip(direct**2, rows, strict=True)
        ],
    )


def run(work):
    rows = list(mixture.measurements())
    d, _, _, _, scale, _ = model.prepare(34, 100, work, [r["angle_deg"] for r in rows])
    return dict(
        training=rows,
        scale=scale,
        coarse=fit(d, rows, 512),
        primary=fit(d, rows, 2048),
        expansion_order=len(d.coefficients),
        maximum_error=float(np.max(d.error(0))),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=reduce.WORK)
    p.add_argument("--out", type=Path, default=DATA / "fit.json")
    a = p.parse_args()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    generate.save_json(a.out, run(a.work))
