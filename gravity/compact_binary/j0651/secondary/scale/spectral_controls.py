"""Calibrate the pressure likelihood, score reserved H-alpha cores and isolate the faint line motion."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from . import sloan


@lru_cache(maxsize=3)
def model(path, grid):
    return sloan.Model(sloan.Shutters(path), grid, {})


def at_gravity(g, path, grid, params):
    m = model(path, grid)
    sol = least_squares(
        lambda p: m.residuals([p[0], g, p[1], p[2]], range(4), range(10)),
        [params[0], params[2], params[3]],
        bounds=([12.1, -250.0, -0.52], [21.5, 250.0, 1.52]),
        x_scale=[1.0, 30.0, 0.08],
        ftol=3e-9,
    )
    return [float(g), float(sol.fun @ sol.fun), *sol.x.tolist()]


def run(path, grid, out, workers):
    obs = json.loads((out / "sloan-nominal.json").read_text())
    nom = obs["fit"]
    par = nom["params"]
    grav = np.unique(np.r_[np.arange(5.85, 7.601, 0.05), par[1]])
    with ProcessPoolExecutor(workers) as pool:
        profile = list(
            pool.map(partial(at_gravity, path=path, grid=grid, params=tuple(par)), grav)
        )
    omitted = np.array(
        [v["params"][:2] for k, v in obs["subsets"].items() if k.startswith("delete-")]
    )
    jack = (len(omitted) - 1) * np.cov(omitted, rowvar=False, ddof=0)
    retained = list(range(10))
    m = model(path, grid)
    controls = {}
    for tag in ("nominal", "stationary_single", "curved", "openwd"):
        r = json.loads((out / ("sloan-" + tag + ".json")).read_text())
        mm = sloan.Model(m.sh, grid, r["configuration"])
        rows = mm.residuals(r["fit"]["params"], [4], retained, True, True)
        z = np.concatenate(
            [((pred - y) / sd)[abs(x - 6562.80) <= 55] for k, j, x, y, sd, pred in rows]
        )
        controls[tag] = dict(
            n=len(z), chi2=float(z @ z), mean_model_minus_observed_sigma=float(z.mean())
        )
    pairs = []
    for velocity in (312.0, 350.0):
        mm = sloan.Model(m.sh, grid, {"k2": velocity, "shape_k2": 331.1})
        pairs.append(mm.residuals(par, range(5), retained))
    lo, hi = pairs
    result = dict(
        profile_fields=["logg", "chi2", "temp_kK", "gamma_kms", "phase_cycles"],
        profile=profile,
        jackknife_covariance_TkK_logg=jack.tolist(),
        direct_secondary_312_350=dict(
            distance_sigma=float(np.linalg.norm(hi - lo)),
            chi2_high_minus_low=float(hi @ hi - lo @ lo),
        ),
        held_alpha_core=controls,
    )
    (out / "spectral-controls.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fits", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    run(a.fits, a.grid, a.out, a.workers)
