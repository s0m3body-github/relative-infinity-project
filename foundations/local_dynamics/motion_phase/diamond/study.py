"""Forecast late driven NV populations. Run from the project root using -m."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from . import model, overlap

HERE = Path(__file__).resolve().parent
TRAIN = np.arange(50)
HALF = np.arange(25, 50)
TARGET = 2 * HALF + 1
LATE = np.arange(50, 100)
TIME = np.arange(1, 101) * 0.008


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def calibration(rabi, ramsey, out):
    fits = {}
    for kind in model.FIXED:
        a, c, cov = model.fit(kind, rabi[TRAIN], ramsey)
        fits[kind] = {"params": a.tolist(), "chi2": c, "cov": cov.tolist()}
    (out / "training.json").write_text(json.dumps(fits, indent=2) + "\n")
    return fits


def estimates(counts, fits):
    x, se = model.normalized(counts[TRAIN])
    direct = 4 * x[HALF] * (1 - x[HALF])
    # Bias correction from independent halves of the acquisitions is scored separately.
    means = {
        "doubling": direct,
        "half": np.full(len(HALF), 0.5),
        "early_mean": np.full(len(HALF), x.mean()),
    }
    variances = {
        "doubling": np.diag(((4 - 8 * x[HALF]) * se[HALF]) ** 2),
        "half": np.zeros((25, 25)),
        "early_mean": np.full((25, 25), np.sum(se**2) / len(x) ** 2),
    }
    for kind, record in fits.items():
        a = np.array(record["params"])
        p = model.populations(a, TIME[TARGET], [])[0]
        jac = np.zeros((len(p), len(a)))
        for i in range(len(a)):
            if i not in model.FIXED[kind]:
                step = np.eye(len(a))[i] * 1e-5
                hi = model.populations(a + step, TIME[TARGET], [])[0]
                lo = model.populations(a - step, TIME[TARGET], [])[0]
                jac[:, i] = (hi - lo) / 2e-5
        means[kind] = p
        variances[kind] = jac @ record["cov"] @ jac.T
    return means, variances


def rank_contrast(prediction, observed):
    order = np.argsort(prediction)
    if np.ptp(prediction) == 0:
        return None
    return float(observed[order[-6:]].mean() - observed[order[:6]].mean())


def summarize(pred, observed, cov):
    err = pred - observed
    statistic = float(err @ np.linalg.solve(cov, err))
    return {
        "rms": rms(err),
        "bias": float(err.mean()),
        "rank_contrast": rank_contrast(pred, observed),
        "chi2": statistic,
        "nominal_p": float(chi2.sf(statistic, len(err))),
    }


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run(out, reuse=False):
    out.mkdir(exist_ok=True, parents=True)
    with np.load(HERE / "counts.npz") as data:
        raw = data["rabi"][:400]
        extra = data["rabi"][400:]
        ramsey = data["ramsey"].sum(axis=0)
    counts = raw.sum(axis=0)
    fits = (
        json.loads((out / "training.json").read_text())
        if reuse
        else calibration(counts, ramsey, out)
    )
    means, variances = estimates(counts, fits)
    terms = overlap.forecast(fits["spin"]["params"], TIME[HALF])
    if not np.allclose(terms[:, :2].sum(axis=1), means["spin"], atol=1e-10, rtol=0):
        raise ArithmeticError("First-half and direct propagation disagree")
    split = [
        model.normalized(group[:, HALF].sum(axis=0))[0]
        for group in (raw[::2], raw[1::2])
    ]
    cross = 2 * (split[0] + split[1]) - 4 * split[0] * split[1]
    result = {}
    rows = []
    for label, shots in [("published", raw), ("additional", extra)]:
        measured, se = model.normalized(shots.sum(axis=0))
        y = measured[TARGET]
        summary = {
            k: summarize(v, y, variances[k] + np.diag(se[TARGET] ** 2))
            for k, v in means.items()
        }
        for k, f in fits.items():
            summary[k]["all_50_late_rms"] = rms(
                model.populations(f["params"], TIME[LATE], [])[0] - measured[LATE]
            )
        x = model.normalized(counts[HALF])[0].clip(0, 1)
        summary["physical_doubling_rms"] = rms(4 * x * (1 - x) - y)
        summary["cross_scan_doubling_rms"] = rms(cross - y)
        summary["pooled_spin_state_rms"] = rms(terms[:, 2] - y)
        summary["observed_range"] = [float(y.min()), float(y.max())]
        summary["target_se_range"] = [float(se[TARGET].min()), float(se[TARGET].max())]
        result[label] = summary
        for i, t in enumerate(TARGET):
            rows.append(
                dict(
                    sample=label,
                    target_ns=8 * (t + 1),
                    measured=y[i],
                    se=se[t],
                    **{k: v[i] for k, v in means.items()},
                    mixed=terms[i, 0],
                    quadratures=terms[i, 1],
                    pooled_state=terms[i, 2],
                )
            )
    # Small replay record for the standard-library simulator. The eigenvectors
    # retain the correlations induced by the common early calibration.
    fixture = {
        "reduced_parameters": [
            format(v, ".10f") for v in fits["zero_detuning"]["params"]
        ],
        "benchmark": means["spin"].tolist(),
        "samples": {},
    }
    for label, shots in [("published", raw), ("additional", extra)]:
        fixture["samples"][label] = shots.sum(axis=0)[TARGET].tolist()
    for kind in ["spin", "zero_detuning"]:
        eig, vec = np.linalg.eigh(variances[kind])
        keep = eig > 1e-16
        fixture[kind + "_factors"] = (vec[:, keep] * np.sqrt(eig[keep])).tolist()
    (out / "fixture.json").write_text(json.dumps(fixture, indent=2) + "\n")
    write_csv(out / "forecasts.csv", rows)
    (out / "scores.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/pulse-references"))
    args = parser.parse_args()
    run(args.out)
