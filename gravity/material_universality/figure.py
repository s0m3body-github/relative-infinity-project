"""Plot the measured pendulum reversal and the terrestrial composition constraints."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse

from simulator.evidence import rows

from .records import DATA, reversal, transfer


def draw(path):
    results = transfer()
    data = rows(DATA / "seattle_runs.csv")
    fitted = reversal()
    fig = plt.figure(figsize=(10.2, 5.9), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=(1.03, 1))
    for j, key in enumerate(("north", "west")):
        ax = fig.add_subplot(grid[j, 0])
        for i, (label, color) in enumerate(
            (("Ti-Be", "#39698a"), ("Be-Ti", "#ae4f2e"))
        ):
            part = [r for r in data if r["orientation"] == label]
            x = [int(r["run"]) for r in part]
            ax.errorbar(
                x,
                [float(r[key]) for r in part],
                yerr=[float(r[key + "_se"]) for r in part],
                color=color,
                marker="o",
                linestyle="none",
                capsize=3,
                label=label,
            )
            ax.hlines(
                fitted[key]["orientation_means"][i],
                min(x) - 0.3,
                max(x) + 0.3,
                color=color,
            )
        ax.axhline(0, color=".65", linewidth=0.7)
        ax.set_xticks(range(1, 7))
        ax.set_ylabel(key.capitalize() + r"   ($10^{-15}$ m s$^{-2}$)")
        if j == 0:
            ax.set_title("Seattle pendulum reversal", loc="left", weight="bold")
            ax.legend(frameon=False, ncols=2, fontsize=9, loc="upper left")
            ax.set_ylim(-14, 18)
        else:
            ax.set_xlabel("Run in acquisition order")
    ax = fig.add_subplot(grid[:, 1])
    d = results["designs"]
    b, z = d["Ti-Pt"]
    s = b / z
    eta, sigma = results["training_eta"], results["training_se"]
    ax.axhspan(
        (eta[0] - sigma[0]) / z,
        (eta[0] + sigma[0]) / z,
        color="#5c8daf",
        alpha=0.22,
        label="Ti–Pt, 1σ",
    )
    y = np.linspace(-0.19, 0.15, 100)
    be_b, be_z = d["Be-Ti"]
    x = (eta[1] - be_z * y) / (be_b - s * be_z)
    width = sigma[1] / abs(be_b - s * be_z)
    ax.fill_betweenx(
        y, x - width, x + width, color="#c28255", alpha=0.25, label="Be–Ti, 1σ"
    )
    transform = np.array([[1.0, 0.0], [s, 1.0]])
    center = transform @ results["beta"]
    cov = transform @ results["covariance"] @ transform.T
    eigen, vectors = np.linalg.eigh(cov)
    rad = np.sqrt(-2 * np.log(0.05) * eigen)
    angle = np.rad2deg(np.arctan2(vectors[1, -1], vectors[0, -1]))
    ax.add_patch(
        Ellipse(
            center,
            2 * rad[1],
            2 * rad[0],
            angle=angle,
            fill=False,
            color="#272e34",
            lw=1.6,
            label="Joint 95% region",
        )
    )
    ax.scatter(*center, marker="+", s=75, color="#272e34")
    ax.scatter(
        0,
        0,
        marker="o",
        facecolor="white",
        edgecolor="#272e34",
        s=32,
        label="Universal free fall",
    )
    ax.set(
        title="Terrestrial composition response",
        xlabel=r"$\beta_B$  ($10^{-12}$)",
        ylabel=r"$\beta_Z+0.01385\,\beta_B$  ($10^{-12}$)",
        xlim=(-240, 215),
        ylim=(y[0], y[-1]),
    )
    ax.title.set_weight("bold")
    ax.legend(loc="lower center", frameon=True, fontsize=8, ncols=2)
    for a in fig.axes:
        a.spines[["top", "right"]].set_visible(False)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    draw(p.parse_args().out)
