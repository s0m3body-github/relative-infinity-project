"""Plot all three measured qubit trajectories on common axes."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from foundations.local_dynamics.phase_carrier.study import table
from .qubit import HERE, reference


def plot(out):
    data = table(HERE / "data/qubit_overlaps.csv")
    fig, axes = plt.subplots(1, 3, sharex=True, sharey=True, figsize=(9, 3.2))
    for ax, drive in zip(axes, ("-2.5", "0", "2.5"), strict=True):
        times = [i / 4 for i in range(241)]
        for speed, name, color, style in (
            (1, "Conventional rate", "#186465", "-"),
            (0.5, "Half rate", "#b25e29", "--"),
        ):
            ax.plot(
                times,
                [reference(float(drive), t, speed) for t in times],
                color=color,
                ls=style,
                label=name,
            )
        rows = [r for r in data if r["drive_MHz"] == drive]
        ax.errorbar(
            [float(r["ns"]) for r in rows],
            [float(r["overlap"]) for r in rows],
            [float(r["spread"]) for r in rows],
            fmt="o",
            color="#292929",
            ms=3,
            capsize=2,
            label="Tomography",
        )
        ax.set_title(f"{float(drive):g} MHz drive")
        ax.set(
            xlim=(-2, 62),
            ylim=(-0.04, 1.05),
            xticks=[0, 20, 40, 60],
            xlabel="Local duration (ns)",
        )
        ax.grid(axis="y", alpha=0.2)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Overlap with prepared state")
    fig.legend(
        *axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False
    )
    fig.tight_layout(rect=[0, 0.13, 1, 1])
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "qubit_speed.png", dpi=170, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/budget-composition"))
    plot(parser.parse_args().out)
