"""Observed shared residuals beside the year-deletion comparison."""

import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from . import overlap, tracks as t, tied


def render():
    here = Path(__file__).parent
    example = lambda k: json.loads(
        (t.BUILD / ("action-" + k + "-result.json")).read_bytes()
    )["models"]["alternate/2"]["13.85"]
    baseline = example("refit")["moving"]["example"]["prior"]["scores"]
    worked = example("shared")["worked"]["example"]
    with np.load(t.BUILD / "arrivals.npz") as data:
        a = dict(data)
    s = a["sigma"] * a["weights"]
    X = a["d"] / s[:, None]
    y = a["y"] / s
    q, _ = np.linalg.qr(X / np.linalg.norm(X, axis=0))
    resid = y - q @ (q.T @ y)

    def average(g):
        return np.array([resid[j] @ (1 / s[j]) / np.linalg.norm(1 / s[j]) for j in g])

    navy, gray, green, red, blue = "#152c42", "#526478", "#007666", "#b84220", "#456cb0"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "text.color": navy,
            "axes.labelcolor": navy,
            "xtick.color": gray,
            "ytick.color": gray,
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b3c4cf",
        }
    )
    fig = plt.figure(figsize=(13, 6.65), facecolor="white")
    fig.text(
        0.055,
        0.923,
        "Two recorders picked up the same fluctuations",
        size=21,
        weight="bold",
    )
    fig.text(
        0.055,
        0.863,
        "PSR J1757−1854   /   23,627 arrival times   /   One fixed orbit for all comparisons on the right",
        color=gray,
        size=12,
    )
    left = fig.add_axes([0.075, 0.23, 0.318, 0.50])
    right = fig.add_axes([0.505, 0.23, 0.455, 0.50])
    left.set_title(
        "Simultaneous Green Bank records",
        fontsize=13,
        loc="left",
        weight="bold",
        pad=31,
    )
    left.plot([-5, 5], [-5, 5], color="#aebbc4", lw=1, ls="--")
    for band, col in zip("LS", (blue, green)):
        x, y = map(average, overlap.pairs(a, 1, band))
        left.scatter(
            x,
            y,
            color=col,
            s=12,
            alpha=0.52,
            lw=0,
            label=f"{band} band   r = {np.corrcoef(x,y)[0,1]:.2f}",
        )
    left.set(
        xlim=(-4.7, 4.7),
        ylim=(-4.7, 4.7),
        xlabel="GUPPI residual",
        ylabel="VEGAS residual",
    )
    left.legend(
        ncol=2,
        frameon=False,
        bbox_to_anchor=(0, 1.10),
        loc="upper left",
        borderaxespad=0,
        fontsize=10,
        handletextpad=0.1,
    )
    right.set_title(
        "What changes when a year is left out?",
        fontsize=13,
        loc="left",
        weight="bold",
        pad=31,
    )
    use = [0, 3, 4, 5, 6, 7, 8]
    right.axhline(tied.LIMIT, c=gray, lw=1, ls="--")
    for col, name, w, offset, m in [
        (blue, "Independent", list(baseline.values()), -0.16, "o"),
        (green, "Shared", worked["measured"], 0, "D"),
        (red, "Shared + spin and DM", worked["combined"], 0.16, "^"),
    ]:
        right.scatter(
            np.arange(7) + offset,
            np.array(w)[use],
            c=col,
            marker=m,
            s=51,
            label=name,
            zorder=3,
        )
    right.set(
        ylim=(0, 53),
        xlim=(-0.6, 6.6),
        xticks=np.arange(7),
        xticklabels=["All"] + [f"−{k}" for k in range(1, 7)],
        ylabel="Change in weighted sum of squares",
    )
    right.text(-0.5, 23.7, "Screen   22.36", color=gray, fontsize=10)
    right.set_xlabel("Full series and omitted observing year")
    right.legend(
        ncol=3,
        loc="upper left",
        bbox_to_anchor=(0, 1.10),
        borderaxespad=0,
        frameon=False,
        fontsize=10,
        handletextpad=0.15,
        columnspacing=1.1,
    )
    for ax in [left, right]:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e7edf0")
    fig.text(
        0.055,
        0.083,
        "Left   792 pairs within one second, in units of formal error after weighting.     Right   Alternating advance, geometry 2, shape 0.905, 13.85 kpc.",
        color=gray,
        size=10,
    )
    fig.text(
        0.055,
        0.043,
        "DM denotes dispersion measure. Each score uses the unrestricted constant orbit with the same noise and spin treatment as the baseline.",
        color=gray,
        size=10,
    )
    fig.savefig(t.BUILD / "receiver.png", dpi=152)


if __name__ == "__main__":
    render()
