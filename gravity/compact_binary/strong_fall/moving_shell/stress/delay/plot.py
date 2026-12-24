"""Generate the survey phase folds and the common-unit orbital decay comparison."""

import argparse
import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from . import survey, survey_record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    d = args.out
    fit = json.loads((d / "survey-fit.json").read_text())
    tmpl = np.loadtxt(d / "eclipse-shape.csv", delimiter=",", skiprows=1)[:, 1]
    s = survey.Survey(d / "survey-photometry.csv", tmpl)
    record = survey_record.report()
    fig = plt.figure(figsize=(9.4, 6.8), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.15, 1])
    colors = ("#ae4b29", "#18636a")
    for idx, (title, rate, color) in enumerate(
        (
            ("Quarter delayed · frozen forecast", fit["rates"]["quarter"], colors[0]),
            ("Orbit measured from the survey", fit["scan"][0][0] * 1e-12, colors[1]),
        )
    ):
        ax = fig.add_subplot(grid[0, idx])
        z0, zp = (0, 0) if idx == 0 else fit["scan"][0][1:3]
        phase, _ = s.phase(rate, z0, zp)
        phase = (phase + 0.5) % 1 - 0.5
        use = s.filters == "zg"
        y = s.mag.copy()
        for o in np.unique(s.oid):
            sub = s.oid == o
            y[sub] -= np.mean(y[sub])
        xs = []
        ys = []
        err = []
        for a, b in zip(
            np.linspace(-0.5, 0.5, 25)[:-1], np.linspace(-0.5, 0.5, 25)[1:]
        ):
            mask = use & (phase >= a) & (phase < b)
            days = np.unique(s.night[mask])
            daily = np.array([np.mean(y[(s.night == n) & mask]) for n in days])
            if len(daily) < 2:
                continue
            xs.append((a + b) / 2)
            ys.append(daily.mean())
            err.append(daily.std(ddof=1) / len(daily) ** 0.5)
        ax.errorbar(xs, ys, yerr=err, fmt="o", color=color, ms=4, capsize=2, lw=1)
        ax.axvline(0, lw=0.8, ls="--", color=".55")
        ax.axhline(0, lw=0.7, color=".65")
        ax.set(
            xlim=(-0.5, 0.5),
            ylim=(0.24, -0.11),
            xlabel="Orbital phase from primary eclipse",
            title=title,
        )
        if idx == 0:
            ax.set_ylabel("Relative ZTF g magnitude")
        ax.spines[["top", "right"]].set_visible(False)
    ax = fig.add_subplot(grid[1, :])
    values = [
        (
            record["comparison"]["points"][0]["observed"],
            record["bootstrap"],
            "Survey · night bootstrap",
            colors[1],
        ),
        (
            record["comparison"]["points"][0]["observed"],
            [record["metrics"]["observed_low"], record["metrics"]["observed_high"]],
            "Survey · including sensitivity checks",
            colors[1],
        ),
        (
            fit["rates"]["prompt"] * 1e12,
            [
                record["standard"]["metrics"]["forecast_low"],
                record["standard"]["metrics"]["forecast_high"],
            ],
            "Prompt · two stellar errors",
            "#3c4d69",
        ),
        (
            fit["rates"]["quarter"] * 1e12,
            [record["metrics"]["forecast_low"], record["metrics"]["forecast_high"]],
            "Quarter delayed · two stellar errors",
            colors[0],
        ),
    ]
    for i, (v, (lo, hi), label, c) in enumerate(values):
        ax.plot([lo, hi], [i, i], color=c, lw=3)
        ax.plot(v, i, "o", color=c, ms=6)
    ax.set_yticks(range(len(values)), [s[2] for s in values])
    ax.invert_yaxis()
    ax.set_xlabel(r"Change in orbital period ($10^{-12}$ s/s)")
    ax.grid(axis="x", alpha=0.22)
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.savefig(d / "ztf-orbital-clock.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
