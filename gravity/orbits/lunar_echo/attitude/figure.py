"""Generate dated station residuals and the independent torque controls."""

import argparse
from datetime import datetime
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from .records import apache, grasse


def make(out):
    fig, ax = plt.subplots(
        2,
        2,
        figsize=(10, 6.6),
        gridspec_kw={"width_ratios": [1.45, 1]},
        layout="constrained",
    )
    labels = [
        "Prior model",
        "Figure coupling only",
        "Precession only",
        "Both terms",
        "JPL DE421",
    ]
    for row, (name, data) in enumerate(
        [("Apache Point", apache()), ("Grasse", grasse())]
    ):
        left, right = ax[row]
        days = [
            datetime.fromisoformat(r["setting"].split()[0])
            for r in data["comparison"]["points"]
        ]
        for k, title, color, symbol in [
            ("control", "Prior model", "#b2b5b6", "."),
            ("combined", "Both terms", "#006b70", "o"),
        ]:
            left.scatter(
                days,
                [100 * x for x in data["signed_errors_m"][k]],
                s=15 if k == "combined" else 24,
                marker=symbol,
                color=color,
                alpha=0.72,
                label=title,
                zorder=3 if k == "combined" else 2,
            )
        left.axhline(0, color=".4", linewidth=0.7)
        left.xaxis.set_major_locator(mdates.MonthLocator())
        left.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
        left.set_xlim(datetime(2026, 1, 16), datetime(2026, 7, 26))
        left.set_ylabel("Predicted − observed (cm)")
        left.set_title(
            name
            + "  ·  "
            + str(data["contrast"]["combined"]["n"])
            + " reflector contrasts",
            loc="left",
            fontsize=12,
        )
        if row == 1:
            left.set_xlabel("2026 UTC transmit date")
        if row == 0:
            left.legend(frameon=False, ncols=2, fontsize=8)
        m = [
            100 * data["contrast"][k]["equal_night_rms_m"]
            for k in ["control", "figure", "precession", "combined", "de421"]
        ]
        right.barh(
            range(5), m, color=["#afb5b5", "#547d8e", "#afb5b5", "#006b70", "#524a79"]
        )
        for i, v in enumerate(m):
            right.text(v + 0.5, i, f"{v:.1f}", va="center", fontsize=9)
        right.axvline(10, ls="--", color="#93451f", linewidth=1, zorder=0)
        right.set_yticks(range(5), labels)
        right.invert_yaxis()
        right.set_xlim(0, 32)
        if row == 1:
            right.set_xlabel("Equal-night RMS (cm)")
        else:
            right.set_title(
                "Dashed line marks the 10 cm criterion", loc="left", fontsize=10
            )
        for a in (left, right):
            a.spines[["top", "right"]].set_visible(False)
    fig.savefig(out, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, default=Path(__file__).parent / "station_residuals.png"
    )
    make(p.parse_args().out)
