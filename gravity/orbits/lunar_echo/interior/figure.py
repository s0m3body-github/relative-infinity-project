"""Draw the 2025 range errors from the frozen forecasts."""

import argparse
from datetime import datetime
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from .records import HERE, report


def plot(out):
    result = report()
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(10.2, 3.8), width_ratios=[1, 1.8], layout="constrained"
    )
    names = ("rigid", "mantle", "core", "both", "de421")
    labels = ("Rigid", "Mantle tide", "Core", "Mantle + core", "JPL DE421")
    for j, key in enumerate(names):
        x = result["contrast"][key]["equal_night_rms_m"]
        a.scatter(x, j, color="#067271" if key == "both" else "#435a71", s=45, zorder=3)
        a.annotate(
            f"{x:.2f} m" if x >= 1 else f"{100 * x:.2f} cm",
            (x, j),
            xytext=(5, 0),
            textcoords="offset points",
            va="center",
            fontsize=9,
        )
    a.axvline(0.10, color="#ae5842", ls="--", lw=1, label="10 cm target")
    a.legend(frameon=False, loc="lower right", fontsize=9)
    a.set(
        xscale="log",
        xlim=(0.045, 80),
        yticks=range(5),
        yticklabels=labels,
        xlabel="Equal-night RMS (m)",
        title="2025 reflector differences",
    )
    a.invert_yaxis()
    rows = result["comparison"]["points"]
    dates = [datetime.fromisoformat(r["setting"].split()[0][:19]) for r in rows]
    e = result["signed_errors_m"]
    for key, label, color in (
        ("both", "Mantle + core", "#067271"),
        ("de421", "JPL DE421", "#a55434"),
    ):
        b.scatter(dates, e[key], s=18, alpha=0.76, lw=0, label=label, color=color)
    b.axhline(0, color="0.5", lw=0.8)
    b.set(
        ylabel="Prediction minus measurement (m)",
        xlabel="Apache Point transmit date in 2025",
        title="Signed errors on the same 79 returns",
    )
    b.set_xlim(datetime(2025, 1, 1), datetime(2025, 12, 31, 23, 59))
    b.xaxis.set_major_locator(mdates.MonthLocator(bymonth=[1, 3, 5, 7, 9, 11]))
    b.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    b.legend(frameon=False, fontsize=9, ncols=2, loc="best")
    for axis in (a, b):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="x" if axis is a else "y", alpha=0.16)
    fig.savefig(out, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "lunar_rotation.png")
    plot(p.parse_args().out)
