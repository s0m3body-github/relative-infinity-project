"""Plot the positive-side impulse transfer and the two chronological eclipse forecasts."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from gravity.compact_binary.j0651.records import DAY, report, timing

from .source import A, cumulative


def draw(out):
    t = np.linspace(0, 1.3, 340)
    emitted = np.array([float(cumulative(str(x))) for x in t])
    absorbed = np.array([float(cumulative(str(x - float(A)))) for x in t])
    fig, ax = plt.subplots(
        1,
        3,
        figsize=(14, 4.0),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.1, 1, 1]},
    )
    teal = "#006d70"
    brown = "#a64518"
    grey = "#364355"
    ax[0].stackplot(
        t,
        absorbed,
        emitted - absorbed,
        labels=["In the mass", "In the light packets"],
        colors=[teal, "#dfb559"],
    )
    ax[0].plot(t, emitted, color=grey, lw=1.6, label="Released by the drive")
    ax[0].axvline(1.125, color=brown, ls="--", lw=1.5)
    ax[0].annotate(
        "First disturbance\nreaches the clock",
        (1.125, 0.48),
        (0.70, 0.40),
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 2},
        arrowprops={"arrowstyle": "->", "color": brown},
        fontsize=9,
    )
    ax[0].set(
        xlabel="Time since launch of the clock flash (L/c)",
        ylabel="Momentum on the positive side / (E/c)",
        xlim=(0, 1.3),
        ylim=(0, 1.32),
    )
    ax[0].set_title("Impulse in transit", loc="left")
    ax[0].legend(frameon=False, fontsize=8, loc="upper left")
    data = report()
    extension = data["extension"]
    primary = data["model_records"]["point_masses"]
    sets = [
        (
            [
                (r.epoch * data["early_linear_period_s"] / DAY)
                for r in timing("journal")[4:]
            ],
            [p["observed"] for p in data["comparison"]["points"]],
            [p["observed_se"] for p in data["comparison"]["points"]],
            primary,
            "11 journal eclipse times",
        ),
        (
            extension["days"],
            extension["observed_early_linear_s"],
            extension["stat_sd_s"],
            extension["point_masses"],
            "8 later eclipse times",
        ),
    ]
    for panel, (days, observed, error, forecast, title) in zip(ax[1:], sets):
        y = np.array(forecast["predictions_s"])
        sd = np.sqrt(np.diag(forecast["covariance_s2"]) - np.array(error) ** 2)
        # The band contains shared forecast error. Target timing bars are drawn separately.
        panel.fill_between(
            days,
            y - 1.96 * sd,
            y + 1.96 * sd,
            color="#c8e3df",
            label="95% forecast mean",
        )
        panel.plot(days, y, color=teal, lw=2, label="Fixed radiation law")
        panel.errorbar(
            days,
            observed,
            yerr=error,
            fmt="o",
            ms=4,
            capsize=2,
            color=grey,
            label="Eclipse timing",
        )
        panel.axhline(0, color=brown, lw=1, ls="--")
        panel.set(
            xlabel="Days from the 2011 epoch",
            ylabel="Arrival vs. early linear clock (s)",
        )
        panel.set_title(title, loc="left")
    ax[-1].legend(frameon=True, fontsize=8, loc="upper right")
    for p in ax:
        p.spines[["top", "right"]].set_visible(False)
        p.grid(axis="y", alpha=0.12)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    draw(p.parse_args().out)
