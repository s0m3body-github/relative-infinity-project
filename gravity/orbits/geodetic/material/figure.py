"""Draw the exact tidal response and the independent curved endpoint evolution."""

import argparse
from math import cos, radians, sin
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .curved_step import evolve
from .tides import response


def draw(path):
    full, half, points = "#12566c", "#be6b2b", "#182c30"
    fig, (shape, torque) = plt.subplots(
        1,
        2,
        figsize=(9.0, 3.65),
        gridspec_kw={"width_ratios": [1, 1.65]},
        layout="constrained",
    )
    for ax in (shape, torque):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
    grid = np.linspace(-1.05, 1.05, 7)
    x, y = np.meshgrid(grid, grid)
    shape.quiver(
        x,
        y,
        2 * x,
        -y,
        color="#b7c8c9",
        angles="xy",
        scale_units="xy",
        scale=8,
        width=0.006,
    )
    for sign, color in ((1, full), (-1, "#805b77")):
        shape.plot(
            [-0.6, 0.6],
            [-sign * 0.8, sign * 0.8],
            color=color,
            lw=2.3,
            marker="o",
            ms=5,
        )
    shape.scatter([0], [0], s=25, color=points, zorder=3)
    shape.set(
        xlim=(-1.25, 1.25),
        ylim=(-1.25, 1.25),
        xticks=(-1, 0, 1),
        yticks=(-1, 0, 1),
        xlabel="Position x / R",
        ylabel="Position y / R",
        aspect="equal",
    )
    shape.set_title(
        "Two orientations in the same tide", fontsize=11, loc="left", pad=12
    )

    difference = float(
        response(cosine=1, sine=0)["tidal_action_per_time"]
        - response(cosine=0, sine=1)["tidal_action_per_time"]
    )
    angles = np.linspace(-90, 90, 361)
    values = -difference * np.sin(2 * np.radians(angles))
    torque.axhline(0, color="#9ba8a9", lw=0.8)
    torque.plot(angles, values, color=full, lw=2.3, label="Full radius")
    torque.plot(
        angles, values / 4, color=half, linewidth=2, ls="--", label="Half radius"
    )
    xs = list(range(-90, 91, 15))
    estimates = []
    amplitude = 1.0e-5
    for degree in xs:
        orientation = {"cosine": cos(radians(degree)), "sine": sin(radians(degree))}
        plus = evolve(amplitude, order=3, **orientation)["torque"]
        minus = evolve(-amplitude, order=3, **orientation)["torque"]
        estimates.append((plus - minus) / (2 * amplitude))
    torque.scatter(
        xs,
        estimates,
        facecolor="white",
        edgecolor=points,
        s=23,
        zorder=3,
        label="Endpoint evolution, full radius",
    )
    torque.set(
        xlim=(-94, 94),
        ylim=(-2.22, 2.2),
        xticks=range(-90, 91, 30),
        yticks=[-2, -1, 0, 1, 2],
        xlabel="Orientation of the rotating diameter (degrees)",
        ylabel="Tidal torque per unit field",
    )
    torque.set_title(
        "Torque reverses with orientation", fontsize=11, loc="left", pad=12
    )
    torque.legend(
        frameon=False, fontsize=8, ncol=1, loc="upper right", labelspacing=0.25
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    draw(parser.parse_args().out)
