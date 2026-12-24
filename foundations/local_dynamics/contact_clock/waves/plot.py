"""Draw the exact rotation test and the public detector residual in its noise ellipse."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse

from .network import archive, as_complex, report


def plot(out):
    data = archive()
    fit = report(data)["network"]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.2), layout="constrained")
    angles = np.linspace(44, 46, 300)
    marked = np.degrees(np.arctan2([119, 120], [120, 119]))
    ax = axes[0]
    for gain, color, style, name in [
        (1, "#135b70", "-", "Prompt transmission"),
        (-7 / 25, "#b65325", "--", "One stored return"),
    ]:
        ax.plot(
            angles,
            gain * np.cos(2 * np.radians(angles)),
            style,
            c=color,
            lw=2,
            label=name,
        )
        ax.scatter(marked, gain * np.cos(2 * np.radians(marked)), color=color, s=35)
    ax.axhline(0, color=".65", lw=0.8)
    ax.axvline(45, color=".78", lw=0.8)
    ax.set(
        xlabel="Angle from the source axis (degrees)",
        ylabel="Normalized returning phase",
        title="One source, two nearby orientations",
        xlim=(44, 46),
    )
    ax.legend(loc="upper right", fontsize=9)
    ax = axes[1]
    a, b = fit["donor_weights"]
    ctrl = np.array([as_complex(row["scores"]) for row in data["controls"]])
    bg = ctrl[:, 0] - a * ctrl[:, 1] - b * ctrl[:, 2]
    bg -= bg.mean()
    ax.scatter(
        bg.real, bg.imag, s=13, color=".55", alpha=0.72, label="Off-event windows"
    )
    cov = np.array(fit["noise_covariance"])
    eig, vec = np.linalg.eigh(cov)
    major = vec[:, -1]
    angle = np.degrees(np.arctan2(major[1], major[0]))
    diam = 2 * np.sqrt(fit["threshold"] * eig)
    ellipse = Ellipse(
        (0, 0),
        diam[-1],
        diam[0],
        angle=angle,
        fill=False,
        edgecolor="#135b70",
        lw=1.6,
        label="95% prediction ellipse",
    )
    ax.add_patch(ellipse)
    x, y = fit["residual"]
    ax.scatter(
        x,
        y,
        marker="*",
        s=170,
        color="#b65325",
        edgecolors=".18",
        lw=0.6,
        label="GW170817",
        zorder=4,
    )
    ax.axhline(0, color=".8", lw=0.8, zorder=0)
    ax.axvline(0, color=".8", lw=0.8, zorder=0)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set(
        xlabel="In-phase residual (noise units)",
        ylabel="Quadrature residual (noise units)",
        title="Hanford minus the two-site forecast",
    )
    ax.legend(loc="upper left", fontsize=8)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    plot(parser.parse_args().out)
