"""Common orbit-fit covariance from pre-2019 nights and sensitivities at held-out echoes."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from . import normal_points as obs
from .dynamics import Forcing
from .light_time import Geometry


def cluster_covariance(design, residual, weights, groups):
    """OLS sandwich for shared state and bias using whole calibration clusters."""
    from scipy.linalg import solve_triangular

    scales = np.linalg.norm(design * np.sqrt(weights[:, None]), axis=0)
    x = design / scales
    _, R = np.linalg.qr(x * np.sqrt(weights[:, None]), mode="reduced")
    scores = defaultdict(lambda: np.zeros(x.shape[1]))
    for row, r, w, g in zip(x, residual, weights, groups, strict=True):
        scores[g] += w * r * row
    s = np.array(list(scores.values())).T
    # (X'WX)^(-1) times each cluster score by two triangular solves.
    coef = solve_triangular(R, solve_triangular(R.T, s, lower=True)) / scales[:, None]
    n, k = design.shape
    m = len(scores)
    return (m / (m - 1)) * ((n - 1) / (n - k)) * (coef @ coef.T)


def run(kernel, orientation, fit, out):
    iers.conf.auto_download = False
    meta = json.loads((fit / "fit.json").read_text())
    points = obs.read()
    with (fit / "times.csv").open() as stream:
        forecasts = list(csv.DictReader(stream))
    if [(p.utc, str(p.target)) for p in points] != [
        (r["utc"], r["reflector"]) for r in forecasts
    ]:
        raise ValueError("Forecast clock records do not match the APOLLO release")
    ep, pck = SPK.open(kernel), PCK.open(orientation)
    g = Geometry(ep, pck, points)
    shape = meta.get("higher_shapes", "none")
    if isinstance(shape, bool):
        shape = "both" if shape else "none"
    force = Forcing(
        ep, pck, meta["start_J2000_TDB_day"], meta["end_J2000_TDB_day"], 0.25, shape
    )
    # A separate linearized integration around the final fitted state for uncertainty propagation.
    sol = force.integrate(
        np.array(meta["initial_km_km_per_day"]),
        1.0,
        0.5,
        meta["torque"],
        variation=True,
    )
    _, days, los = g.predict(lambda t: sol(t)[:3].T)
    tangent = sol(days)[6:].T.reshape(-1, 6, 6)[:, :3]
    D = np.column_stack(
        (1000 * np.einsum("ni,nij->nj", los, tangent), np.ones(len(points)))
    )
    train = np.array([p.utc < obs.SPLIT for p in points])
    early = [p for p, tr in zip(points, train) if tr]
    nights = [r.utc[:10] for r in early]
    count = Counter(nights)
    w = np.array([1 / count[d] for d in nights])
    e = np.array(
        [
            (float(r["propagated_s"]) - float(p.time_s)) * obs.C / 2
            for p, r, tr in zip(points, forecasts, train)
            if tr
        ]
    )
    v = {}
    for key, gs in [("night", nights), ("calendar_month", [d[:7] for d in nights])]:
        v[key] = cluster_covariance(D[train], e, w, gs)
    out.mkdir(parents=True, exist_ok=True)
    (out / "orbit_covariance.json").write_text(
        json.dumps({k: m.tolist() for k, m in v.items()}, indent=2) + "\n"
    )
    with (out / "orbit_partials.csv").open("w", newline="") as stream:
        wr = csv.writer(stream, lineterminator="\n")
        wr.writerow(
            [
                "utc",
                "reflector",
                "dx_m_per_km",
                "dy_m_per_km",
                "dz_m_per_km",
                "dvx_m_per_km_day",
                "dvy_m_per_km_day",
                "dvz_m_per_km_day",
                "range_bias_gain",
            ]
        )
        wr.writerows(
            [p.utc, p.target, *row]
            for p, row in zip(
                [p for p, tr in zip(points, train) if not tr], D[~train], strict=True
            )
        )
    for k, m in v.items():
        sd = np.sqrt(np.einsum("ni,ij,nj->n", D[~train], m, D[~train]))
        print(
            k,
            "forecast state+bias SE metres [min,median,max]",
            np.quantile(sd, [0, 0.5, 1.0]),
        )
    ep.close()
    pck.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("kernel", "orientation", "fit", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    a = p.parse_args()
    run(a.kernel, a.orientation, a.fit, a.out)
