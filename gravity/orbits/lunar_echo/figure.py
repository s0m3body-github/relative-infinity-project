"""Dated one-way-equivalent APOLLO residuals on the same station observations."""

from collections import defaultdict
from datetime import date
from fractions import Fraction
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from . import normal_points as obs
from . import records


def main():
    points = obs.read()
    rows = records.read_times(points)
    fig, axes = plt.subplots(
        2, 1, figsize=(10.3, 6.1), sharex=True, constrained_layout=True
    )
    for ax, scale, curves in [
        (axes[0], 1, [("quadrupole_s", "#88483a", "Quadrupoles")]),
        (
            axes[1],
            100,
            [
                ("degree4_s", "#175c78", "Integrated orbit, through degree four"),
                ("de421_s", "#b2682c", "DE421 orbit"),
            ],
        ),
    ]:
        for key, color, label in curves:
            dates, residuals = [], []
            nights = defaultdict(list)
            for p, r in zip(points, rows, strict=True):
                if p.utc < obs.SPLIT:
                    continue
                d = date.fromisoformat(p.utc[:10])
                value = float((Fraction(r[key]) - p.time_s) * obs.C / 2) * scale
                nights[d].append(value)
                dates.append(d)
                residuals.append(value)
            ax.scatter(dates, residuals, s=5, color=color, alpha=0.16, linewidth=0)
            ax.scatter(
                list(nights),
                [mean(v) for v in nights.values()],
                s=15,
                color=color,
                label=label,
            )
        ax.axhline(0, color=".55", lw=0.7)
        ax.grid(axis="y", alpha=0.2)
        ax.legend(frameon=False, fontsize=9, loc="upper left", ncols=len(curves))
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set(
        title="APOLLO echo forecasts, 69 held-out observing nights",
        ylabel="Forecast − observed (m)",
    )
    axes[1].set(ylabel="Forecast − observed (cm)", xlabel="UTC transmit date")
    axes[1].xaxis.set_major_locator(mdates.MonthLocator(interval=3))
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    fig.savefig(obs.HERE / "lunar_echoes.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
