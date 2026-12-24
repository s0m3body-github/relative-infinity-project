"""Fit the published primary velocities with one mean and phase per observing night."""

import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from ..orbit import early_clock
from .physical import attenuation

DATA = Path(__file__).parent / "data"
PERIOD = early_clock()[1]


def fit(t, v, sd, nights, duration, second_harmonic=False):
    labels, idx = np.unique(nights, return_inverse=True)
    phase = 2 * np.pi * (t - np.floor(t[0])) * 86400 / PERIOD
    a = np.array([attenuation(seconds, PERIOD) for seconds in duration])
    start = [615.0]
    for j in range(len(labels)):
        m = idx == j
        x = np.column_stack(
            [np.ones(m.sum()), a[m] * np.sin(phase[m]), a[m] * np.cos(phase[m])]
        )
        mean, s, c = np.linalg.lstsq(x / sd[m, None], v[m] / sd[m], rcond=None)[0]
        start.extend([mean, np.arctan2(c, s)])
    if second_harmonic:
        start.extend([0.0, 0.0])

    def residual(p):
        mean, offset = p[1 : 1 + 2 * len(labels)].reshape(-1, 2).T
        arg = phase + offset[idx]
        model = mean[idx] + a * p[0] * np.sin(arg)
        if second_harmonic:
            model += np.sinc(2 * duration / PERIOD) * (
                p[-2] * np.sin(2 * arg) + p[-1] * np.cos(2 * arg)
            )
        return (model - v) / sd

    sol = least_squares(residual, start)
    cov = np.linalg.inv(sol.jac.T @ sol.jac)
    chi = float(sol.fun @ sol.fun)
    dof = len(v) - len(sol.x)
    return dict(
        amplitude=float(sol.x[0]),
        formal_sd=float(np.sqrt(cov[0, 0])),
        scatter_sd=float(np.sqrt(cov[0, 0] * max(1.0, chi / dof))),
        chi2=chi,
        dof=dof,
        means=sol.x[1 : 1 + 2 * len(labels) : 2].tolist(),
        phases=sol.x[2 : 1 + 2 * len(labels) : 2].tolist(),
        residuals_kms=(sol.fun * sd).tolist(),
        n=len(v),
    )


def campaign(file, duration):
    with (DATA / file).open() as fh:
        t, v, sd = np.array(
            [[float(x) for x in r.values()] for r in csv.DictReader(fh)]
        ).T
    n = t.astype(int)
    night = np.unique(n)
    dt = np.broadcast_to(duration, t.shape)

    def subset(m):
        return fit(t[m], v[m], sd[m], n[m], dt[m])

    full = fit(t, v, sd, n, dt)
    lost = [subset(n != j)["amplitude"] for j in night]
    return dict(
        nights=night.tolist(),
        fit=full,
        instantaneous=fit(t, v, sd, n, np.zeros_like(dt)),
        harmonic=fit(t, v, sd, n, dt, True),
        individual=[subset(n == j) for j in night],
        delete_night=lost,
        delete_sd=float(np.std(lost) * np.sqrt(len(lost) - 1)),
    )


def run(out):
    result = {
        "early_120s": campaign("mmt-2011.csv", 120.0),
        "early_150s": campaign("mmt-2011.csv", 150.0),
        "early_135s": campaign("mmt-2011.csv", 135.0),
        "later_90s": campaign("mmt-2012.csv", 90.0),
    }
    (out / "velocities.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    run(p.parse_args().out)
