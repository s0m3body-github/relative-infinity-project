"""Rebuild the figures' pointwise comparisons and numerical and apparatus checks."""

import csv
from bisect import bisect_left
from dataclasses import replace
from math import exp, sqrt
from pathlib import Path
from statistics import mean

from . import finite, reference
from .apparatus import CAL

HERE = Path(__file__).resolve().parent
BRANCHES = ("all", "g", "e")


def acceptance_sensitivity():
    """Independent readout interpretation from supplement VIII, including the 20 ns wait."""
    change = 1 - exp(-0.020 * CAL.relaxation_rate)
    up, down = CAL.bath_excited * change, (1 - CAL.bath_excited) * change
    return replace(
        CAL,
        ground_fidelity=(1 - up) / (1 - up + down),
        excited_fidelity=(1 - down) / (1 - down + up),
    )


def interpolate(curve, x):
    i = bisect_left([a for a, _ in curve], x)
    if not 0 < i < len(curve):
        raise ValueError("No extrapolation of a published curve")
    (x0, y0), (x1, y1) = curve[i - 1 : i + 1]
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


def main():
    with (HERE / "authors_curves.csv").open() as f:
        curves = {k: [] for k in BRANCHES}
        for r in csv.DictReader(f):
            curves[r["branch"]].append(
                (float(r["angle_pi"]), float(r["authors_curve_photons"]))
            )
    with (HERE / "measurements.csv").open() as f:
        measurements = list(csv.DictReader(f))
    # Vary one reported calibration at a time. These are sensitivity checks;
    # the data provide no common covariance for turning them into a joint error.
    variants = {
        "T1_5.2us": replace(CAL, relaxation_rate=1 / 5.2),
        "T1_5.8us": replace(CAL, relaxation_rate=1 / 5.8),
        "Fe_0.839": replace(CAL, excited_fidelity=0.839),
        "Fe_0.895": replace(CAL, excited_fidelity=0.895),
        "Fg_0.970": replace(CAL, ground_fidelity=0.970),
        "Fg_1.000": replace(CAL, ground_fidelity=1.0),
    }
    for p in (0.086, 0.090):
        variants[f"initial_e_{p:.3f}"] = replace(
            CAL, initial_excited=p, bath_excited=p / (0.892 + p)
        )
    with (HERE / "calibration_sensitivity.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ("varied_input", "all_rmse_photons", "g_rmse_photons", "e_rmse_photons")
        )
        for name, settings in variants.items():
            predictions = [
                reference.predict(float(row["angle_pi"]), apparatus=settings)
                for row in measurements
            ]
            errors = [
                sqrt(
                    mean(
                        (p[i] - float(row[k])) ** 2
                        for p, row in zip(predictions, measurements, strict=True)
                    )
                )
                for i, k in enumerate(BRANCHES)
            ]
            w.writerow((name, *(f"{e:.7f}" for e in errors)))
    alternate = acceptance_sensitivity()
    detail = []
    for row in measurements:
        x = float(row["angle_pi"])
        finite_main, standard = finite.predict(x), reference.predict(x)
        finer, finest = finite.predict(x, 512), finite.predict(x, 1024)
        fine_std = reference.predict(x, 1024)
        acceptance = reference.predict(x, apparatus=alternate)
        for i, branch in enumerate(BRANCHES):
            y = float(row[branch])
            detail.append(
                {
                    "angle_pi": x,
                    "branch": branch,
                    "measured": y,
                    "finite": finite_main[i],
                    "standard": standard[i],
                    "finite_minus_measured": finite_main[i] - y,
                    "standard_minus_measured": standard[i] - y,
                    "finite_512": finer[i],
                    "finite_1024": finest[i],
                    "standard_1024": fine_std[i],
                    "authors_curve": interpolate(curves[branch], x),
                    "acceptance_trial": acceptance[i],
                }
            )
    with (HERE / "comparisons.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=detail[0], lineterminator="\n")
        w.writeheader()
        for r in detail:
            w.writerow(
                {k: f"{v:.9f}" if isinstance(v, float) else v for k, v in r.items()}
            )
    for b in BRANCHES:
        rows = [r for r in detail if r["branch"] == b]
        print(
            b,
            "RMSE (finite, standard, published line, acceptance sensitivity)",
            *(
                round(sqrt(mean((r[k] - r["measured"]) ** 2 for r in rows)), 6)
                for k in ("finite", "standard", "authors_curve", "acceptance_trial")
            ),
        )
    for k, m in (
        ("finite", "finite_512"),
        ("finite_512", "finite_1024"),
        ("standard", "standard_1024"),
        ("finite", "standard"),
        ("finite_1024", "standard_1024"),
    ):
        print("max difference", k, m, max(abs(r[k] - r[m]) for r in detail))
    print(
        "outcome-blind paired RMSE floor",
        sqrt(mean(((float(r["e"]) - float(r["g"])) / 2) ** 2 for r in measurements)),
    )


if __name__ == "__main__":
    main()
