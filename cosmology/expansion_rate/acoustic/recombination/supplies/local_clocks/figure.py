"""Compare the two frozen clocks with measured slopes and reference-offset sensitivity."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt

from . import records


def render(output):
    f = json.loads((records.HERE / "clock-fits.json").read_text())
    branches = records.physical()["branches"]
    teal = "#16746c"
    rust = "#b34c31"
    ink = "#253742"
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.45, 1]}
    )
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(colors=ink)
        ax.grid(axis="x", color="#d8dfe1", linewidth=0.6)
        ax.set_axisbelow(True)
    rows = [("PTB ion / Cs", records.DONOR, records.DONOR_SE)]
    for label, q in [
        ("Independent clocks", f["bipm"]),
        ("Separate era offsets", f["checks"]["instrument and reference era"]),
        ("Strontium only", f["checks"]["strontium"]),
        ("Ytterbium only", f["checks"]["ytterbium"]),
    ]:
        rows.append((label, q["drift"], q["errors"][0]))
    left.axvline(0, color="#899394", lw=1, ls=":")
    for n, color, ls, label in [
        ("red negative", rust, "--", "−6.33 trial"),
        ("red positive", teal, "-.", "+2.72 trial"),
    ]:
        left.axvline(
            branches[n]["drift_1e17_per_year"], color=color, ls=ls, lw=1.6, label=label
        )
    for i, (_, d, se) in enumerate(rows):
        left.errorbar(
            d,
            i,
            xerr=se,
            fmt="o",
            ms=6,
            color=ink if i != 1 else teal,
            capsize=4,
            lw=1.8,
        )
    left.set(
        yticks=range(len(rows)),
        yticklabels=[a for a, *_ in rows],
        ylim=(4.6, -0.6),
        xlim=(-11, 8),
        xlabel="Optical / caesium drift  ($10^{-17}$ per year)",
    )
    left.set_title(
        "What the clocks measured", loc="left", fontweight="bold", pad=12, color=ink
    )
    left.legend(
        ncol=2, frameon=False, loc="upper left", bbox_to_anchor=(0, -0.20), fontsize=9
    )
    jump = f["reference_jump"]
    grid = sorted([(float(k), v[2]) for k, v in jump["grid"].items() if float(k) <= 50])
    start = (
        abs(branches["red negative"]["drift_1e17_per_year"] - f["bipm"]["drift"])
        / f["bipm"]["errors"][0]
    )
    x, y = zip((0, start), *grid, strict=True)
    right.plot(x, y, "o-", color=rust, ms=5, lw=1.6)
    right.axhline(1.96, ls=":", color=ink, lw=1)
    cross = sum(jump["crossing_interval"]) / 2
    right.plot([cross], [1.96], "o", color=ink, ms=5)
    right.annotate(
        "1.96 at a jump of 21.4",
        (cross, 1.96),
        xytext=(2, 1.38),
        fontsize=9,
        arrowprops={"arrowstyle": "->", "color": ink, "lw": 0.8},
        color=ink,
    )
    right.set(
        xlim=(-2, 52),
        ylim=(0.95, 3.3),
        ylabel="Distance from −6.33 trial (σ)",
        xlabel="Reference-change uncertainty  ($10^{-17}$)",
    )
    right.set_title(
        "Sensitivity to calibration", loc="left", fontweight="bold", pad=12, color=ink
    )
    fig.subplots_adjust(left=0.18, right=0.98, bottom=0.27, top=0.88, wspace=0.31)
    fig.savefig(output, dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    render(p.parse_args().output)
