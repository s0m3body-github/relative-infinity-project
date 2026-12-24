"""Draw the prescribed contact benchmark with the reference length per cycle set to one."""

from math import cos, pi
from pathlib import Path

import matplotlib.pyplot as plt

if __name__ == "__main__":
    cycles = [pi * i / 240 for i in range(241)]
    fig, ax = plt.subplots(figsize=(6.1, 2.4), layout="constrained")
    ax.plot(
        cycles, [1] * len(cycles), color="#59666b", linestyle="--", label="Flat patch"
    )
    ax.plot(
        cycles,
        [cos(c / 2) for c in cycles],
        color="#007471",
        lw=2.5,
        label="Wave, focusing direction",
    )
    ax.plot(pi, 0, "o", color="#007471", clip_on=False)
    ax.annotate(
        "Local contact",
        (pi, 0),
        xytext=(-8, 12),
        textcoords="offset points",
        ha="right",
    )
    ax.set(
        xlim=(0, pi + 0.07),
        ylim=(0, 1.15),
        xlabel="Cycles on the central reference",
        ylabel="Separation / initial separation",
    )
    ax.legend(frameon=False, loc="lower left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(Path(__file__).with_name("encounter.svg"))
