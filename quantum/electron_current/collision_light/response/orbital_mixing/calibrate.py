"""Check historical inversions and fit the common encounter strength using only 100 eV data."""

import argparse
import json
from math import pi
from statistics import median
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from .. import mixture
from ..material_channels.calibration import targets
from .contact import DATA
from .spectrum import AngularResponse


def fit(count, kind):
    obs = list(targets())
    fn = AngularResponse(count, 100, [r["angle_deg"] for r in obs], kind)

    def score(g):
        return sum(
            mixture.signed_error(v, r) ** 2
            for v, r in zip(fn.intensities(g)[:, 2], obs, strict=True)
        )

    grid = np.linspace(-1, 1, 2049)
    losses = np.array([score(g) for g in grid])
    candidates = [(v, score(v)) for v in (-1.0, 0.0, 1.0)]
    for i in range(1, len(grid) - 1):
        if losses[i - 1] >= losses[i] <= losses[i + 1]:
            sol = minimize_scalar(
                score,
                method="bounded",
                bounds=(grid[i - 1], grid[i + 1]),
                options={"xatol": 1e-13},
            )
            candidates.append((float(sol.x), float(sol.fun)))
    best, ss = min(candidates, key=lambda pair: pair[1])
    scan = np.linspace(-pi / 2, pi / 2, 1025)
    slopes = np.array([fn.total_derivative(x) for x in scan])
    historical = {}
    for orient in (1, -1):
        rows = []
        for i, r in enumerate(obs):
            roots = {}
            slope = orient * slopes[512, i]
            if slope > 0:
                edges = []
                for side in (-1, 1):
                    a, b = 512, 512 + side
                    while 0 < b < 1024 and orient * slopes[b, i] > 0:
                        a, b = b, b + side
                    lo, hi = sorted((scan[a], scan[b]))
                    edges.append(
                        brentq(lambda g: fn.total_derivative(g)[i], lo, hi)
                        if orient * slopes[b, i] <= 0
                        else scan[b]
                    )
            for k in ("lower", "observed", "upper", "pixel_lower", "pixel_upper"):
                try:
                    roots[k] = (
                        float(brentq(lambda g: fn.intensities(g)[i, 2] - r[k], *edges))
                        if slope > 0
                        else None
                    )
                except ValueError:
                    roots[k] = None
            rows.append(dict(angle=r["angle_deg"], slope=float(slope), **roots))
        estimators = {
            k: (
                median(r[k] for r in rows)
                if all(r[k] is not None for r in rows)
                else None
            )
            for k in roots
        }
        historical[str(orient)] = dict(rows=rows, median=estimators)
    return dict(
        joint=best,
        summed_squared_bars=ss,
        zero_and_limits=candidates[:3],
        extrema=candidates[3:],
        grid_best=float(grid[np.argmin(losses)]),
        half_grid_best=float(grid[::2][np.argmin(losses[::2])]),
        historical=historical,
        predictions=fn.intensities(best)[:, 2].tolist(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    args = p.parse_args()
    (DATA / f"fit{args.count}.json").write_text(
        json.dumps(
            {
                k: fit(args.count, k)
                for k in ("mixed", "sequential-dipole", "elastic-mixed")
            },
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )
