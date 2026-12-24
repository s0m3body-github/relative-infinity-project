"""Draw the recovered fountain points and annual-amplitude sensitivity checks."""

import csv
from pathlib import Path
from datetime import date, timedelta

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def load(name):
    with (HERE / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def draw():
    points = load("fountain_points")
    waves = load("waveform")
    fits = {row["fit"]: row for row in load("fits")}
    published = load("published")[0]
    dates = [
        date(1858, 11, 17)
        + timedelta(days=55199 + round(float(row["days_from_perihelion"])))
        for row in points
    ]
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(9.3, 3.15), gridspec_kw={"width_ratios": [1.48, 1]}
    )
    fig.subplots_adjust(left=0.09, right=0.98, top=0.83, bottom=0.20, wspace=0.65)
    blue = "#116579"
    ax.axhline(0, color="#8b969a", lw=0.8)
    ax.errorbar(
        dates,
        [float(r["observed_minus_intercept_e15"]) for r in waves],
        yerr=[float(r["sigma_e15"]) for r in points],
        fmt="o",
        color=blue,
        ms=3,
        capsize=2,
        lw=0.8,
    )
    ax.set(
        title="Fountain comparisons",
        ylabel="Fractional ratio minus offset (10⁻¹⁵)",
        xlabel="Measurement year",
    )
    values = [(float(published["value"]), float(published["standard_uncertainty"]))]
    for tag in ["fixed_phase", "dated_distance", "cosine_with_drift", "omit_2010"]:
        r = fits[tag]
        values.append((10 * float(r["amplitude_e15"]), 10 * float(r["se_high_e15"])))
    bx.axvline(0, color="#8b969a", ls="--", lw=0.9)
    for i, (a, e) in enumerate(values):
        bx.errorbar(
            a, i, xerr=e, fmt="o", capsize=3, color=blue if i < 4 else "#a7542f", ms=4
        )
    bx.set(
        yticks=range(5),
        yticklabels=[
            "Published",
            "Figure refit",
            "Dated distance",
            "With drift",
            "Omit 2010",
        ],
        xlabel="Semiamplitude (10⁻¹⁶)",
        title="Annual solar response",
        ylim=(4.6, -0.6),
    )
    bx.tick_params(axis="y", length=0)
    for a in (ax, bx):
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(labelsize=8)
    plt.rcParams["svg.hashsalt"] = "rb-cs-fountain"
    fig.savefig(HERE / "fountain.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    draw()
