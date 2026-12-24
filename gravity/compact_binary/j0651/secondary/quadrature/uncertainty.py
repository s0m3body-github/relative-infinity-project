"""Preserve eclipse-shape correlations by resampling complete orbital cycles."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
import json
from pathlib import Path

import numpy as np

from . import geometry as g


@lru_cache(maxsize=3)
def inputs(out, case):
    archive = json.loads((out / (case + "-geometry.json")).read_text())
    data = g.Photometry(out / "gemini-photometry.csv")
    for j, s in enumerate(archive["noise_scales"]):
        data.sd[data.block == j] *= s
    return archive, data


def draw(index, out, case):
    archive, data = inputs(out, case)
    variant = archive["configuration"]
    rng = np.random.default_rng(20261204 + index)
    y = data.y.copy()
    rv = data.rv_centre
    mask = data.use
    _, labels = np.unique(data.cycle[mask], return_inverse=True)
    signs = rng.choice([-1.0, 1.0], size=labels.max() + 1)[labels]
    normal = rng.normal()
    vals = []
    try:
        for k, opt in [
            (None, archive["best"]),
            (331.1, archive["trials"]["331.1"]["optical"]),
        ]:
            data.y = y.copy()
            res, _ = data.evaluate(np.array(opt["theta"]), opt["k2"], variant)
            # Scale the residuals by lost degrees of freedom before the cluster sign flip.
            correction = np.sqrt(opt["data_points"] / opt["dof"])
            data.y[mask] = y[mask] + data.sd[mask] * res * (signs * correction - 1)
            data.rv_centre = opt["theta"][9] + data.rv_sd * normal
            fit = g.fit(data, k, variant, [*opt["theta"], opt["k2"]])
            rates = [
                g.rate(fit, law, s)
                for law in ("reference", "candidate")
                for s in (0, 1)
            ]
            vals.append([fit["k2"], *fit["theta"], *rates])
    finally:
        data.y = y
        data.rv_centre = rv
    return vals


FIELDS = [
    "k2",
    "r1",
    "r2",
    "incl",
    "g_light",
    "r_light",
    "epoch_Jan",
    "epoch_Mar15",
    "epoch_Mar16",
    "relative_delay_s",
    "k1",
    "GR_spin0",
    "GR_spin1",
    "H_spin0",
    "H_spin1",
]


def run(out, case, n, workers):
    with ProcessPoolExecutor(workers) as pool:
        x = np.array(
            list(pool.map(partial(draw, out=out, case=case), range(n), chunksize=4))
        )
    res = {
        "draws": n,
        "fields": FIELDS,
        "interval_percentiles": [2.5, 16, 50, 84, 97.5],
    }
    with (out / (case + "-draws.csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["assumption", "draw", *FIELDS])
        for j, key in enumerate(("optical_K2", "fixed_331.1")):
            z = x[:, j]
            writer.writerows([[key, i, *np.round(v, 9)] for i, v in enumerate(z)])
            res[key] = dict(
                percentiles={
                    name: np.percentile(z[:, i], res["interval_percentiles"]).tolist()
                    for i, name in enumerate(FIELDS)
                },
                covariance=np.cov(z, rowvar=False).tolist(),
                k2_faces=[int(sum(z[:, 0] < 220.01)), int(sum(z[:, 0] > 499.99))],
            )
    (out / (case + "-uncertainty.json")).write_text(json.dumps(res, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--case", choices=("roche", "free_modulation"), required=True)
    p.add_argument("--draws", type=int, default=200)
    p.add_argument("--workers", type=int, default=5)
    a = p.parse_args()
    run(a.out, a.case, a.draws, a.workers)
