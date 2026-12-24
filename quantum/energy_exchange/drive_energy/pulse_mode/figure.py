"""Plot the strongest held-out trace and the bounds from all nine settings."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ..traces.analyse import TARGET
from .study import read


def main(out):
    traces = read(out / "traces.csv")
    sample = sorted(
        (
            r
            for r in traces
            if r["rule"] == "nominal"
            and r["observable"] == "e_minus_g"
            and float(r["angle_pi"]) == 2.6
        ),
        key=lambda r: int(r["time_ns"]),
    )
    time = [int(r["time_ns"]) for r in sample]
    ranks = read(out / "rank_floor.csv")
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.2, 4.3), layout="constrained")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
    left.plot(
        time,
        [float(r["full"]) for r in sample],
        color="#007369",
        linewidth=2.3,
        label="Traveling field",
    )
    left.plot(
        time,
        [float(r["literal"]) for r in sample],
        color="#b15623",
        linewidth=2,
        linestyle="--",
        label="One oscillator",
    )
    left.scatter(
        time,
        [float(r["observed"]) for r in sample],
        color="#272736",
        s=16,
        zorder=3,
        label="Stevens et al., Fig. 2",
    )
    left.set_title("Qubit-selected power at 2.6π", loc="left", fontweight="bold")
    left.set(xlabel="Time in pulse (ns)", ylabel="Excited minus ground (photons/ns)")
    left.legend(frameon=False, fontsize=9)
    angles = [float(r["angle_pi"]) for r in ranks]
    lower = [float(r["max_rms_lower_bound"]) for r in ranks]
    right.scatter(angles, lower, s=38, color="#325f92", label="Lower bound")
    right.axhline(TARGET, color="#813c40", linestyle="--", label="Original target")
    right.set_title("Best possible common pulse shape", loc="left", fontweight="bold")
    right.set(
        xlabel="Labeled qubit rotation (units of π)",
        ylabel="Lower bound on larger trace RMS (photons/ns)",
        ylim=(0, 0.013),
    )
    right.set_xticks([0.4, 0.8, 1.2, 1.6, 2, 2.6])
    right.legend(frameon=False, fontsize=9)
    fig.savefig(out / "pulse_modes.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/drive-pulse-mode"))
    main(parser.parse_args().out)
