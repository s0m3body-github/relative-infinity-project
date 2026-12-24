"""Daily hydrogen spectra and the effect of retaining alternative calibrations."""

import argparse
from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from .records import analysis, rows


def draw(path):
    data, r = rows("brandt.csv"), analysis()
    fig, axes = plt.subplots(
        2, 1, figsize=(8, 6.6), layout="constrained", height_ratios=[1.25, 1]
    )
    ax, lower = axes
    for batch, color in zip(
        r["batches"], ("#1c5e85", "#995914", "#20775d"), strict=True
    ):
        samples = [v for v in data if v["batch"] == batch["name"]]
        dates = [date.fromisoformat(v["local_date"]) for v in samples]
        ax.errorbar(
            dates,
            [float(v["frequency_khz"]) for v in samples],
            yerr=[float(v["stat_khz"]) for v in samples],
            fmt="o",
            ms=4,
            color=color,
            alpha=0.88,
            capsize=2,
            lw=1,
        )
        ax.plot(
            [min(dates), max(dates)],
            [batch["center"]] * 2,
            color=color,
            lw=2,
            label=f"Vacuum setup {batch['name']}",
        )
    ax.set_xlim(date(2020, 7, 1), date(2020, 12, 10))
    ax.set_ylim(-36, 7)
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax.set_ylabel("2S–8D frequency offset (kHz)")
    ax.set_xlabel("Observation date in 2020")
    ax.legend(ncols=3, loc="upper left", frameon=False, fontsize=8)
    ax.set_title(
        "Daily hydrogen frequencies after the Stark corrections",
        loc="left",
        weight="bold",
    )
    scenarios = [
        ("nominal", "Published cubic extrapolation"),
        ("numerical_power_model", "Numerical line model"),
        ("free_batches", "Separate vacuum-setup offsets"),
        ("free_drift", "Free linear drift"),
    ]
    lower.axvline(0, color="#555555", lw=0.8)
    for i, (name, _) in enumerate(scenarios):
        result = r["fits"][name]
        lower.errorbar(
            result["value"],
            i,
            xerr=result["se"],
            fmt="o",
            capsize=3,
            color="#1c5e85" if i < 2 else "#804321",
        )
    lower.set_yticks(range(len(scenarios)), [s for _, s in scenarios])
    lower.invert_yaxis()
    lower.margins(y=0.18)
    lower.set_xlabel("Fractional frequency-ratio change per unit solar potential / c²")
    lower.set_title(
        "Inferred 2S–8D solar response, one standard error", loc="left", weight="bold"
    )
    for panel in axes:
        panel.spines[["top", "right"]].set_visible(False)
        panel.grid(axis="x", alpha=0.16)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    draw(parser.parse_args().out)
