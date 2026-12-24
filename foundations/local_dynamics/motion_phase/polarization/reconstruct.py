"""Refit 21 unambiguous Fig. 2a marker pairs and check the periods in Fig. S1b."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

from . import selection as sel


def refit_scan():
    with (sel.HERE / "scan_pixels.csv").open() as f:
        rows = list(csv.DictReader(f))
    coeffs, measured = [], []
    for r in rows:
        alpha = np.pi * (float(r["alpha_px"]) - 634) / 342.2
        beta = np.pi * (430 - float(r["beta_px"])) / 350.5
        point = (
            np.cos(alpha) * np.sin(beta),
            np.sin(alpha) * np.sin(beta),
            np.cos(beta),
        )
        u, v, _ = sel.basis(point)
        coeffs.append((np.array(u) + 1j * np.array(v)) / np.sqrt(2))
        p = float(r["component_px"])
        measured.append(
            (777.5 - p) / 32.84 if r["cut"] == "bottom" else 6 + (1127 - p) / 55.4
        )
    mat = np.array(coeffs)

    def phasor(x):
        return np.array([x[0] + 1j * x[1], x[2] + 1j * x[3], x[4]])

    def residuals(x):
        return np.abs(mat @ phasor(x)) - measured

    # Fix the unobservable common phase by choosing real Bz. No held-out data
    # or reported ellipse enters a starting point or the objective.
    rng = np.random.default_rng(28)
    fits = [least_squares(residuals, rng.uniform(-6, 6, 5)) for _ in range(32)]
    best = min(fits, key=lambda fit: fit.cost)
    field = phasor(best.x)
    if field[2].real < 0:
        field = -field
    return (
        field,
        np.sqrt(np.mean(best.fun**2)),
        np.linalg.svd(best.jac, compute_uv=False),
    )


def trace_fit(times, data, errors):
    def cost(rate):
        angle = 2 * np.pi * times * rate
        mat = np.column_stack([np.ones(len(times)), np.cos(angle), np.sin(angle)])
        mat = mat / errors[:, None]
        y = data / errors
        pars = np.linalg.lstsq(mat, y, rcond=None)[0]
        return np.sum((y - mat @ pars) ** 2)

    grid = np.arange(0.25, 124.9, 0.125)  # 4 microsecond spacing, Nyquist at 125 kHz
    best = grid[np.argmin([cost(freq) for freq in grid])]
    fit = minimize_scalar(cost, bounds=(best - 0.125, best + 0.125), method="bounded")
    return fit.x


def summarize(out, plot):
    out.mkdir(parents=True, exist_ok=True)
    rows = sel.readings()
    models = ("vector", "reference", "no handedness", "equal strengths", "mixed")
    rates = {m: sel.transfer(rows, m) for m in models}
    rates["nominal axes"] = sel.transfer(rows, calibrated=False)
    field, err, singular = refit_scan()
    print("21-marker ellipse, amplitudes and phases", np.abs(field), -np.angle(field))
    print("scan RMS (µT), local Jacobian singular values", err, singular)

    def refit_rate(axis, q):
        return np.sqrt(float(sel.weight(1, 1, q))) * sel.component(
            field, sel.bias(axis), q
        )

    anchor = float(rows[2]["effective_khz"])
    rates["21-marker refit"] = [
        anchor * refit_rate(r["axis"], int(r["q"])) / refit_rate("z", -1) for r in rows
    ]
    y = np.array([float(r["effective_khz"]) for r in rows])
    keep = np.arange(6) != 2
    for model, p in rates.items():
        print(
            model,
            "five-rate rms, max |residual| (kHz)",
            np.sqrt(np.mean((np.array(p)[keep] - y[keep]) ** 2)),
            max(abs(np.array(p) - y)),
        )

    def handed_ratio(p):
        return (p[3] / p[5]) / (p[0] / p[2])

    print(
        "double ratios observed, predicted, mixed, erased",
        *(
            handed_ratio(p)
            for p in [y, rates["vector"], rates["mixed"], rates["no handedness"]]
        ),
    )
    with (out / "rate_comparison.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "axis",
                "q",
                "effective_khz",
                "fit_se_khz",
                *rates,
                "minus_observed",
                "standard_minus_observed",
                "minus_standard",
                "drift_low",
                "drift_high",
                "PE1_half_khz",
                "PE1_full_khz",
                "table_conversion_ratio",
            ]
        )
        for i, r in enumerate(rows):
            q = int(r["q"])
            full = sel.MAGNETON_KHZ_UT * sel.response(r["axis"], q, "reference")
            # Two independent per-setting gains bounded by 1%, shared within each axis.
            factors = (0.99 / 1.01, 1.01 / 0.99) if r["axis"] == "x" else (1.0, 1.0)
            p = rates["vector"][i]
            ref = rates["reference"][i]
            ratio = y[i] / (
                sel.MAGNETON_KHZ_UT * sel.spin_moment(q, 0) * float(r["field_uT"])
            )
            w.writerow(
                [
                    r["axis"],
                    q,
                    y[i],
                    r["fit_se_khz"],
                    *(v[i] for v in rates.values()),
                    p - y[i],
                    ref - y[i],
                    p - ref,
                    *(p * k for k in factors),
                    full / 2,
                    full,
                    ratio,
                ]
            )
    traces = np.genfromtxt(sel.HERE / "traces.csv", delimiter=",", names=True)
    for q in (0, -1):
        t = traces[traces["q"] == q]
        print(
            "trace q, kHz",
            q,
            trace_fit(t["pulse_us"] / 1000, t["population"], t["figure_se"]),
        )
    if plot:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(
            1, 2, figsize=(8.4, 3.6), layout="constrained", sharey=True
        )
        for j, (ax, axis) in enumerate(zip(axes, ("z", "x"), strict=True)):
            sl = slice(3 * j, 3 * j + 3)
            for model, offset, marker, color in [
                ("vector", -0.14, "s", "#176955"),
                ("no handedness", 0.14, "x", "#b36b20"),
            ]:
                ax.scatter(
                    np.arange(3) + offset,
                    rates[model][sl],
                    marker=marker,
                    c=color,
                    label=model.capitalize(),
                )
            ax.errorbar(
                range(3),
                y[sl],
                yerr=[float(r["fit_se_khz"]) for r in rows[sl]],
                fmt="ko",
                label="Measured",
            )
            ax.set(
                xticks=range(3),
                xticklabels=["σ+", "π", "σ−"],
                title=f"Bias along {axis} coil",
                ylim=(0, 54),
            )
            ax.spines[["top", "right"]].set_visible(False)
        axes[0].set_ylabel("Population oscillation rate (kHz)")
        axes[1].legend(frameon=False, fontsize=8)
        fig.savefig(out / "rates.png", dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/polarization/results"))
    p.add_argument("--figure", action="store_true")
    args = p.parse_args()
    summarize(args.out, args.figure)
