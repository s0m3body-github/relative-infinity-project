"""Plot passive relaxation and driven scattering against the measured circuit observables."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import comparison, passive


def reproduce(path):
    fig, (atom, mirror) = plt.subplots(1, 2, figsize=(11.2, 4.1), layout="constrained")
    blue, orange = "#155b81", "#b34e22"
    _, rates = passive.forecast()
    f, y, local, _ = zip(*rates, strict=True)
    atom.scatter(
        f,
        y,
        s=14,
        facecolor="white",
        edgecolor=blue,
        linewidth=0.9,
        label="Measured decay",
    )
    atom.plot(f, local, c=blue, lw=1.8, label="From 15 spectroscopic splittings")
    atom.scatter(
        passive.F0,
        passive.FLOOR,
        c=orange,
        marker="D",
        s=28,
        zorder=3,
        label="Dark-lifetime calibration",
    )
    atom.set(
        xlabel="Qubit frequency (GHz)", ylabel="Relaxation rate (1/µs)", ylim=(0, None)
    )
    atom.set_title("A   Passive emission", loc="left", weight="bold", fontsize=12)
    atom.legend(frameon=False, fontsize=9)
    rows = comparison.predictions()
    for port, color in (("S12", blue), ("S22", orange)):
        entries = [r for r in rows if r[0].port == port]
        phase = [r[0].alpha for r in entries]
        test = [r for r in entries if r[0].split == "test"]
        mirror.scatter(
            [r[0].alpha for r in test],
            [r[1] for r in test],
            s=13,
            facecolors="white",
            edgecolors=color,
            linewidth=0.8,
            label=f"{port} data",
        )
        mirror.plot(phase, [r[2] for r in entries], c=color, lw=1.6)
        mirror.plot(phase, [r[3] for r in entries], c=color, lw=1.3, ls="--")
    mirror.plot([], [], color="0.25", lw=1.6, label="Local model")
    mirror.plot([], [], color="0.25", lw=1.3, ls="--", label="Published calculation")
    mirror.set(
        xlabel="Relative modulation phase (degrees)",
        ylabel="Power / mean of four controls",
        xticks=(-180, -90, 0, 90, 180),
        ylim=(0, None),
    )
    mirror.set_title(
        "B   Driven two-qubit mirror at 6.1249 GHz",
        loc="left",
        weight="bold",
        fontsize=12,
    )
    mirror.legend(frameon=False, fontsize=8, ncol=2)
    for ax in (atom, mirror):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    reproduce(p.parse_args().out)
