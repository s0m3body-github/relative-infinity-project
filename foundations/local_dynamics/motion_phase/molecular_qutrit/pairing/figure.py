"""Finite-frequency pairings and their joint A and B forecasts."""

import argparse
import csv
import json
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
import numpy as np
from scipy.spatial import ConvexHull
from .probe import mass

HERE = Path(__file__).parent


def draw(out):
    obj = json.loads((HERE / "paired_ensembles.json").read_text())
    with (HERE / "regions.csv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if (r["mode"], r["prep"], r["schedule"], r["state"])
            == ("window", "pulses", "center-0.54", "12")
        ]
    with (HERE / "replay.csv").open() as f:
        read = {r["channel"]: r for r in csv.DictReader(f)}
    fig, ax = plt.subplots(
        1,
        3,
        figsize=(12, 3.8),
        layout="constrained",
        gridspec_kw={"width_ratios": [1, 1, 1.3]},
    )
    for a, s, title in zip(
        ax[:2], ("minus", "plus"), ("Negative A − B", "Positive A − B")
    ):
        m = mass(obj["witnesses"][s])
        im = a.imshow(
            (m * m.size).T,
            extent=(0, 100, 0, 100),
            origin="lower",
            norm=LogNorm(0.005, 64),
            cmap="cividis",
            interpolation="nearest",
        )
        a.set(
            title=title,
            xlabel="0–1 frequency percentile",
            xticks=[0, 50, 100],
            yticks=[0, 50, 100],
        )
    ax[0].set_ylabel("1–2 frequency percentile")
    fig.colorbar(
        im,
        ax=ax[:2],
        orientation="horizontal",
        shrink=0.75,
        label="Joint density relative to independent shifts",
    )
    a = ax[2]
    points = np.array([(float(r["A"]), float(r["B"])) for r in rows])
    hull = ConvexHull(points)
    a.fill(*points[hull.vertices].T, color="#cbdde1", label="Attainable from controls")
    x, y = [read[k + "/12"] for k in ("A", "B")]
    ox, oy = float(x["measured"]), float(y["measured"])
    ex, ey = float(x["repeat_band"]), float(y["repeat_band"])
    a.add_patch(
        Rectangle((ox - ex, oy - ey), 2 * ex, 2 * ey, facecolor="#f5d399", alpha=0.7)
    )
    a.scatter(
        [ox],
        [oy],
        s=40,
        color="#312a22",
        marker="o",
        label="Measurement and repeat bands",
    )
    a.plot(
        [float(x["minus"]), float(x["plus"])],
        [float(y["minus"]), float(y["plus"])],
        color="#842d3a",
        marker="D",
        ms=5,
        label="Two constructed ensembles",
    )
    a.axline((0, 0), slope=1, lw=0.8, ls="--", color="0.5")
    a.set(xlabel="Route A", ylabel="Route B", title="1−i2 population reading")
    a.legend(loc="lower center", bbox_to_anchor=(0.5, -0.47), frameon=False, fontsize=8)
    fig.savefig(out, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "pairings.png")
    draw(p.parse_args().out)
