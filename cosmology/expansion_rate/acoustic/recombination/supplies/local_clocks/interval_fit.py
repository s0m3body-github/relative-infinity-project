"""Fit the closed time intervals with uncertain instrument zeros and a free reference phase."""

import argparse
import json
from datetime import date, timedelta
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

from . import intervals
from . import reduce_clocks as old
from .inputs import orbit_average
from .records import physical


def design(rows, epochs, *, leap_seconds=False):
    a = np.array([int(r["start"]) for r in rows])
    b = np.array([int(r["end"]) for r in rows])
    dates = sorted(set(a) | set(b))
    index = {d: i for i, d in enumerate(dates)}
    duration = (b - a).astype(float)
    if leap_seconds:
        for july_or_january in (57204, 57754):
            duration += ((a < july_or_january) & (b >= july_or_january)) / 86400.0
    phase = np.zeros((len(rows), len(dates)))
    for i, (start, end) in enumerate(zip(a, b, strict=True)):
        phase[i, index[start]] = 1 / duration[i]
        phase[i, index[end]] = -1 / duration[i]
    names = [(r["clock"], r["reference_year"] if epochs else "") for r in rows]
    return (a + b) / 2, phase, old.indicators(names), sorted(set(names))


def readings(rows):
    return np.array(
        [-float(r["eal_minus_clock"]) - float(r["reference_offset"]) for r in rows]
    )


def calibration_steps(rows, result):
    optical = [r for r in rows if int(r["optical"])]
    _, phase, offsets, names = design(optical, True)
    X = np.column_stack((phase, offsets))
    L = np.linalg.cholesky(old.evaluation_covariance(optical))
    Z = solve_triangular(L, X, lower=True)
    # Estimate only contrasts in the exact row space of the design.
    contrasts = np.linalg.pinv(Z, rcond=1e-12)
    y = readings(optical)
    values = {}
    for step, identified in result["steps"].items():
        if not identified["all_cycles"]:
            continue
        label, eras = step.split()
        early, late = eras.split("/")
        row = np.zeros(X.shape[1])
        row[phase.shape[1] + names.index((label, early))] = -1
        row[phase.shape[1] + names.index((label, late))] = 1
        w = solve_triangular(L.T, row @ contrasts, lower=False)
        if max(abs(w @ X - row)) > 1e-8:
            raise ValueError(f"Unidentified clock offset for {step}.")
        values[step] = {
            "late_minus_early": float(w @ y),
            "se": float(np.linalg.norm(row @ contrasts)),
        }
    return values


def fit(
    rows,
    ephemeris,
    epochs,
    *,
    rho_b=1.0,
    link="endpoints",
    leap_seconds=False,
    cited_b=False,
):
    mid, phase, offsets, _ = design(rows, epochs, leap_seconds=leap_seconds)
    opt = np.array([int(r["optical"]) for r in rows])
    shape = np.array(
        [
            ephemeris[(r["start"], r["end"])] if o else 0
            for r, o in zip(rows, opt, strict=True)
        ]
    )
    X = np.column_stack([opt * (mid - old.REFERENCE) / old.YEAR, shape, phase, offsets])
    y = readings(rows)
    C = old.evaluation_covariance(rows, rho_b=rho_b, link=link, cited_b=cited_b)
    beta, V, W, residual, chi2, rank = old.gls(y, X, C)
    years = np.array([(date(1858, 11, 17) + timedelta(days=int(v))).year for v in mid])
    shifts = np.array(
        [W[:, years == yr] @ residual[years == yr] for yr in sorted(set(years))]
    )
    clusters = len(shifts)
    cluster_se = np.sqrt((shifts.T @ shifts).diagonal() * clusters / (clusters - 1))
    return {
        "rows": len(rows),
        "clocks": len({r["clock"] for r in rows}),
        "drift": float(beta[0]),
        "annual": float(beta[1]),
        "se": np.sqrt(V.diagonal()).tolist(),
        "covariance": V.tolist(),
        "year_cluster_se": cluster_se.tolist(),
        "chi2": chi2,
        "dof": len(rows) - rank,
    }


def calculate():
    earlier, extra = intervals.input_tables()
    all_rows = earlier + extra
    graph = intervals.audit(all_rows)
    windows = sorted({(r["start"], r["end"]) for r in all_rows if int(r["optical"])})
    half = (1 / old.PERI - 1 / old.APH) / 2
    mean = (1 / old.PERI + 1 / old.APH) / 2
    shape = {w: (orbit_average(*map(int, w)) - mean) / half for w in windows}
    fits = {}
    for name, rows in (("all", all_rows), ("new records alone", extra)):
        for mode, epochs in (("instrument", False), ("instrument and era", True)):
            fits[name + ", " + mode] = fit(rows, shape, epochs)
    for name, controls in (
        ("independent links", {"link": "independent"}),
        ("independent B", {"rho_b": 0.0}),
        ("B by cited evaluation", {"cited_b": True}),
        ("elapsed SI seconds", {"leap_seconds": True}),
    ):
        fits[name + ", instrument and era"] = fit(all_rows, shape, True, **controls)
    predictions = {
        name: r["drift_1e17_per_year"] for name, r in physical()["branches"].items()
    }
    predictions["fixed masses"] = 0.0
    for result in fits.values():
        result["comparison"] = {
            name: {
                "prediction": value,
                "prediction_minus_data": value - result["drift"],
                "signed_se": (value - result["drift"]) / result["se"][0],
            }
            for name, value in predictions.items()
        }
    omissions = {}
    for lab in sorted({old.lab(r["clock"]) for r in all_rows}):
        trial = fit([r for r in all_rows if old.lab(r["clock"]) != lab], shape, True)
        omissions[lab] = {"drift": trial["drift"], "se": trial["se"][0]}
    return {
        "optical_graph": graph,
        "optical_steps": calibration_steps(all_rows, graph),
        "optical_to_cs": fits,
        "one_lab_omitted_era_fit": omissions,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.parse_args().output.write_text(json.dumps(calculate(), indent=2) + "\n")
