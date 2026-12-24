"""Forecast two resolved atomic return traces from early data in Fig. S1b."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from .reconstruct import trace_fit
from .selection import HERE


def design(t, f):
    angle = 2 * np.pi * f * t
    return np.column_stack((np.ones_like(t), np.cos(angle), np.sin(angle)))


def jacobian(t, f, coeffs):
    mat = design(t, f)
    return np.column_stack(
        (mat, 2 * np.pi * t * (coeffs[2] * mat[:, 1] - coeffs[1] * mat[:, 2]))
    )


def fit(t, y, se):
    f = trace_fit(t, y, se)
    mat = design(t, f)
    coeffs = np.linalg.lstsq(mat / se[:, None], y / se, rcond=None)[0]
    jac = jacobian(t, f, coeffs) / se[:, None]
    return f, coeffs, np.linalg.inv(jac.T @ jac)


def rising_count(series, threshold, radius):
    signs = np.where(
        series - radius > threshold, 1, np.where(series + radius < threshold, -1, 0)
    )
    resolved = signs[signs != 0]
    return np.sum((resolved[:-1] == -1) & (resolved[1:] == 1))


def forecast(data, out, figure=False):
    out.mkdir(parents=True, exist_ok=True)
    calibrations = {}
    if figure:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(
            2, 1, figsize=(9, 5.2), sharex=True, layout="constrained"
        )
    with (out / "return_forecast.csv").open("w", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(
            (
                "q",
                "pulse_us",
                "observed",
                "figure_se",
                "predicted",
                "calibration_se",
                "predicted_minus_observed",
                "near_return",
            )
        )
        for q in (0, -1):
            series = data[data["q"] == q]
            t, y, se = (
                series["pulse_us"] / 1000,
                series["population"],
                series["figure_se"],
            )
            early, late = t <= 0.400, t > 0.500
            assert (early.sum(), late.sum()) == (100, 125) and np.all(se > 0)
            f, coeff, cov = fit(t[early], y[early], se[early])
            calibrations[str(q)] = {
                "frequency_khz": float(f),
                "coefficients": coeff.tolist(),
                "covariance": cov.tolist(),
            }
            plain_f, plain_c, _ = fit(t[early], y[early], np.ones(early.sum()))
            plain = design(t[late], plain_f) @ plain_c
            plain_near = plain - plain_c[0] >= np.hypot(*plain_c[1:]) * np.cos(
                np.pi / 6
            )
            print(
                f"Equal-weight early-fit sensitivity q={q}, late RMS="
                f"{np.mean((plain-y[late])**2)**0.5:.6f}, near-return residual="
                f"{(plain-y[late])[plain_near].mean():.6f}"
            )
            if figure:
                ax = axes[0 if q == 0 else 1]
                ax.errorbar(
                    1000 * t,
                    y,
                    yerr=se,
                    fmt=".",
                    ms=2,
                    lw=0.5,
                    color="#455b6a",
                    label="Published population",
                )
                for region, color, name in (
                    (early, "#126d52", "Early calibration"),
                    (late, "#b24b1e", "Forecast"),
                ):
                    fine = np.linspace(t[region].min(), t[region].max(), 1500)
                    ax.plot(
                        1000 * fine,
                        design(fine, f) @ coeff,
                        color=color,
                        lw=1.4,
                        label=name,
                    )
                ax.set(
                    ylabel="Ground-state fraction", title=f"Resolved transition q = {q}"
                )
                ax.axvspan(400, 500, color="0.9", zorder=-1)
            t, y, se = t[late], y[late], se[late]
            predicted = design(t, f) @ coeff
            jac = jacobian(t, f, coeff)
            variance = np.diag(se**2) + jac @ cov @ jac.T
            delta = predicted - y
            stat = delta @ np.linalg.solve(variance, delta)
            near = predicted - coeff[0] >= np.hypot(*coeff[1:]) * np.cos(np.pi / 6)
            return_se = np.sqrt(variance[np.ix_(near, near)].sum()) / sum(near)
            print(
                f"q={q} f={f:.6f} ± {np.sqrt(cov[-1,-1]):.6f} kHz, "
                f"late RMS={np.sqrt(np.mean(delta**2)):.6f}, chi²={stat:.2f}/125, "
                f"p={chi2.sf(stat,125):.4g}, {sum(near)} near-return readings, "
                f"mean residual={delta[near].mean():.6f} ± {return_se:.6f}"
            )
            print(
                "Resolved upward midpoint crossings (forecast, measured):",
                rising_count(predicted, coeff[0], 0),
                rising_count(y, coeff[0], 1.96 * se),
            )
            pred_se = np.sqrt(np.diag(jac @ cov @ jac.T))
            writer.writerows(
                (q, round(tx * 1000), obs, err, p, ps, d, int(r))
                for tx, obs, err, p, ps, d, r in zip(
                    t, y, se, predicted, pred_se, delta, near, strict=True
                )
            )
    if figure:
        axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, 1.42), ncol=3)
        axes[-1].set_xlabel("Microwave pulse duration (µs)")
        fig.savefig(out / "return_forecast.png", dpi=180)
        plt.close(fig)
    (out / "early_fits.json").write_text(json.dumps(calibrations, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/rubidium-closure"))
    parser.add_argument("--figure", action="store_true")
    args = parser.parse_args()
    forecast(
        np.genfromtxt(HERE / "traces.csv", delimiter=",", names=True),
        args.out,
        args.figure,
    )
