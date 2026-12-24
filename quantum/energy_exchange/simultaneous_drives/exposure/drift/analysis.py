"""Fit raw-shot line centres and quantify repetition order and scan drift sensitivity."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

from ...temperature.extract import resonance
from ..extract import PI_NS
from ..records import weights
from .shots import HERE, MATCH


def spectrum(freq, counts, wins, q, line):
    def fit(subset):
        k = counts[:, subset].sum(axis=1)
        n = wins[:, subset].sum(axis=1)
        p = np.divide(n, k, out=np.full(len(k), np.nan), where=k > 0)
        return resonance(freq, p, k, PI_NS[q - 1], line)

    center, se, bins, scatter = fit(slice(None))
    loo = np.array([fit(np.arange(8) != i)[0] for i in range(8)])
    halves = [fit(slice(0, 4)), fit(slice(4, 8))]
    return {
        "center_MHz": center,
        "se_kHz": se * 1000,
        "bins": bins,
        "excess_rms": scatter,
        "jackknife_kHz": 1000 * np.sqrt(7 / 8 * np.sum((loo - loo.mean()) ** 2)),
        "first_MHz": halves[0][0],
        "last_MHz": halves[1][0],
        "first_se_kHz": 1000 * halves[0][1],
        "last_se_kHz": 1000 * halves[1][1],
        "block_selected": counts.sum(axis=0).tolist(),
    }


def scan_check(rows, q, line):
    """Fit differences on other plotted settings, keeping the shared interpolation covariance."""
    centers = "center_MHz" if line == "rabi" else "gaussian_MHz"
    uncert = "se_MHz" if line == "rabi" else "gaussian_se_MHz"
    amp = [r for r in rows if r["protocol"] == "amplitude"]
    tim = [r for r in rows if r["protocol"] == "duration"]
    ia = np.array([i for i in range(1, len(amp)) if i not in MATCH["amplitude"]])
    energy = np.array([(float(amp[i]["amplitude_mV"]) / 1000.0) ** 2 * 2 for i in ia])
    jt = []
    W = []
    for j in range(1, len(tim)):
        if j in MATCH["duration"] or (q == 4 and j == 14) or (q == 6 and j >= 20):
            continue
        e = 0.2**2 * float(tim[j]["duration_us"])
        if not energy[0] <= e <= energy[-1]:
            continue
        jt.append(j)
        W.append(weights(energy.tolist(), e))
    jt = np.array(jt)
    W = np.array(W)

    def vector(source, ids, k):
        return np.array([float(source[i][k]) for i in ids]) * 1000

    d = W @ vector(amp, ia, centers) - vector(tim, jt, centers)
    cov = (W * vector(amp, ia, uncert) ** 2) @ W.T + np.diag(
        vector(tim, jt, uncert) ** 2
    )
    design = np.column_stack((np.ones(len(jt)), W @ (ia / 20), -jt / 24))
    chol = np.linalg.cholesky(cov)
    X = solve_triangular(chol, design, lower=True)
    y = solve_triangular(chol, d, lower=True)
    pars = np.linalg.lstsq(X, y, rcond=None)[0]
    chi2 = np.linalg.norm(y - X @ pars) ** 2
    dof = len(jt) - 3
    c = np.array([0.0, 0.5, -0.75])
    se = np.sqrt(c @ np.linalg.solve(X.T @ X, c))
    return {
        "control_duration_indices": jt.tolist(),
        "control_amplitude_indices": ia.tolist(),
        "n": len(jt),
        "parameters_kHz": pars.tolist(),
        "condition": float(np.linalg.cond(X)),
        "chi2": chi2,
        "dof": dof,
        "predicted_contrast_kHz": c @ pars,
        "conditional_se_kHz": se,
        "inflated_se_kHz": se * max(1.0, np.sqrt(chi2 / dof)),
    }


def contrast(spectra, field):
    signed = np.array([-1.0, 1.0, 1.0, -1.0])
    return 1000 * signed @ np.array([s[field] for s in spectra])


def combined_error(spectra, field):
    return np.linalg.norm([s[field] for s in spectra])


def run(data):
    with (HERE.parent / "data/centers.csv").open() as f:
        parent = list(csv.DictReader(f))
    output = {}
    with np.load(data / "shot_blocks.npz") as src:
        for q in range(1, 7):
            rows = [r for r in parent if int(r["spin"]) == q]
            output[str(q)] = {}
            for line in ("rabi", "gaussian"):
                spectra = []
                for protocol in ("amplitude", "duration"):
                    key = f"q{q}_{protocol}"
                    cs = [r for r in rows if r["protocol"] == protocol]
                    c = src[key + "_selected"]
                    n = src[key + "_flips"]
                    x = src[key + "_freq"]
                    for i, index in enumerate(MATCH[protocol]):
                        record = spectrum(x, c[i], n[i], q, line)
                        reference = float(
                            cs[index][
                                "center_MHz" if line == "rabi" else "gaussian_MHz"
                            ]
                        )
                        record["archived_center_difference_Hz"] = (
                            record["center_MHz"] - reference
                        ) * 1.0e6
                        spectra.append(record)
                drift = scan_check(rows, q, line)
                value = contrast(spectra, "center_MHz")
                err = combined_error(spectra, "se_kHz")
                output[str(q)][line] = {
                    "value_kHz": value,
                    "se_kHz": err,
                    "first_kHz": contrast(spectra, "first_MHz"),
                    "last_kHz": contrast(spectra, "last_MHz"),
                    "first_se_kHz": combined_error(spectra, "first_se_kHz"),
                    "last_se_kHz": combined_error(spectra, "last_se_kHz"),
                    "jackknife_se_kHz": combined_error(spectra, "jackknife_kHz"),
                    "fitted_drift": drift,
                    "after_linear_drift_kHz": value - drift["predicted_contrast_kHz"],
                    "after_linear_drift_se_kHz": np.hypot(
                        err, drift["inflated_se_kHz"]
                    ),
                    "spectra": spectra,
                }
    (data / "fits.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=HERE / "data")
    run(p.parse_args().data)
