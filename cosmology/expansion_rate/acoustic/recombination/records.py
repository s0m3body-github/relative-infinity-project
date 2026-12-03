"""Transfer one low-band EE power calibration to the withheld damping tail."""

import gzip
import json
from math import sqrt
from pathlib import Path

from quantum.electron_current.field_analysis import dot, solve
from simulator.comparison import Reading, Score, paired_report

from ..distances import squared_residual

HERE = Path(__file__).resolve().parent
CONTROLS = 12
BINS = tuple(range(CONTROLS)) + tuple(range(22, 72))
THRESHOLD = 67.5048065495412  # 95th percentile of chi-square(50)


def observations():
    def read(name):
        with gzip.open(HERE / "spt" / f"SPT3G_D1_TnE_lite_{name}.txt.gz", "rt") as file:
            return [[float(x) for x in line.split()] for line in file]

    measured = read("bdp")
    cov = read("cov")
    # Likelihood order is 52 TT bins, 72 TE bins, 72 EE bins.
    indices = [124 + b for b in BINS]
    return [measured[i][0] for i in indices], [
        [cov[i][j] for j in indices] for i in indices
    ]


def gain_weights(shape, cov, controls):
    template = shape[:controls]
    solution = solve(
        [row[:controls] for row in cov[:controls]], [[x] for x in template]
    )
    inv = [r[0] for r in solution]
    norm = dot(template, inv)
    return [x / norm for x in inv]


def transfer(shape, data, cov, controls=CONTROLS):
    weights = gain_weights(shape, cov, controls)
    gain = dot(weights, data[:controls])
    if gain <= 0:
        raise ValueError("This calibration requires a positive power response.")
    high = shape[controls:]
    variance = sum(
        w * dot(other[:controls], weights)
        for w, other in zip(weights, cov[:controls], strict=True)
    )
    cross = [dot(row[:controls], weights) for row in cov[controls:]]
    total = [
        [
            cov[controls + i][controls + j]
            + a * b * variance
            - a * cross[j]
            - b * cross[i]
            for j, b in enumerate(high)
        ]
        for i, a in enumerate(high)
    ]
    return gain, [gain * x for x in high], total


def score(model, data, cov):
    shape = model["central"]["bins"]
    gain, predictions, total = transfer(shape, data, cov)
    diffs = [p - x for p, x in zip(predictions, data[CONTROLS:], strict=True)]
    measurement_only = squared_residual(diffs, total)
    slopes = []
    for pair in model["variations"]:
        side = []
        for curve in pair:
            factor = dot(gain_weights(curve, cov, CONTROLS), data[:CONTROLS])
            side.append([factor * x for x in curve[CONTROLS:]])
        slopes.append([(p - m) / 2 for m, p in zip(*side, strict=True)])
    for i, a in enumerate(zip(*slopes)):
        for j, b in enumerate(zip(*slopes)):
            total[i][j] += dot(a, b)
    chi = squared_residual(diffs, total)
    low = [gain * x - y for x, y in zip(shape[:CONTROLS], data[:CONTROLS], strict=True)]
    metrics = {
        "chi_squared": chi,
        "threshold_95": THRESHOLD,
        "scored_bins": len(predictions),
        "low_power_gain": gain,
        "control_chi_squared_11dof": squared_residual(
            low, [r[:CONTROLS] for r in cov[:CONTROLS]]
        ),
        "chi_squared_before_external_errors": measurement_only,
        "electron_scale": model["central"]["q"],
    }
    return Score(predictions, chi <= THRESHOLD, metrics)


def report():
    data, cov = observations()
    models = json.loads((HERE / "forecasts.json").read_text())
    target = [
        Reading(f"EE ell {400 + 50 * b}–{449 + 50 * b}", data[i], sqrt(cov[i][i]))
        for i, b in enumerate(BINS)
        if i >= CONTROLS
    ]
    result = paired_report(
        "spt-electron-scale",
        "https://doi.org/10.1103/7wt3-9v2y",
        "Joint squared residual at most 67.505 on 50 EE bands after one low-band gain and shared external uncertainties.",
        "Ordinary electron at the same local rate and galaxy matter density",
        "µK²",
        target,
        score(models["galaxy electron"], data, cov),
        score(models["ordinary electron"], data, cov),
        family="ΛCDM and atomic recombination",
    )
    result["alternative_forecasts"] = {}
    for label in (
        "WMAP standard",
        "red-giant electron",
        "alpha rival",
        "alpha matched angle",
    ):
        alt = score(models[label], data, cov)
        result["alternative_forecasts"][label] = {
            "status": "PASS" if alt.passed else "GAP",
            "metrics": alt.metrics,
            "alpha_ratio": models[label]["central"]["alpha_ratio"],
            "points": [
                {
                    "setting": point["setting"],
                    "prediction": p,
                    "predicted_minus_observed": p - point["observed"],
                    "mass_trial_minus_alternative": point["hajduch"] - p,
                }
                for point, p in zip(
                    result["comparison"]["points"], alt.predictions, strict=True
                )
            ],
        }
    result["nonlinear_profiles"] = json.loads((HERE / "profiles.json").read_text())
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--report",
        action="store_true",
        help="Include the signed band residuals and nonlinear profiles.",
    )
    if parser.parse_args().report:
        output = report()
    else:
        data, cov = observations()
        models = json.loads((HERE / "forecasts.json").read_text())
        output = {name: score(m, data, cov).metrics for name, m in models.items()}
    print(json.dumps(output, indent=2))
