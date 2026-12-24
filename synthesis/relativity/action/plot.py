"""Plot measured contours, both shape choices and the conditional decay forecast."""

import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from . import singha, epochs
from .verify import BUILD


def main():
    records = json.loads((BUILD / "action-epochs-result.json").read_bytes())["models"]
    navy, blue, red, gray = "#163047", "#00756f", "#b64520", "#496377"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": "#b3c4cf",
            "axes.labelcolor": navy,
            "text.color": navy,
            "xtick.color": gray,
            "ytick.color": gray,
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.55))
    fig.subplots_adjust(left=0.085, right=0.97, bottom=0.245, top=0.75, wspace=0.31)
    fig.text(
        0.028,
        0.91,
        "PSR J1757−1854    /    One binary observed over 8,200 orbits",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.028,
        0.839,
        "A  •  Spin orientation changes the timing signal",
        fontsize=13,
        weight="bold",
    )
    fig.text(
        0.535,
        0.839,
        "B  •  Two distance ranges fit the decay",
        fontsize=13,
        weight="bold",
    )
    for j, c in zip((2, 1, 0), ("#e7eef5", "#ccddeb", "#a7c7df")):
        x, y = singha.read(j).T
        left.fill(
            (x - singha.X0) / singha.DX, 3590 + (y - singha.Y0) / singha.DY, color=c
        )
    for k in range(1, 5):
        row = records[f"alternate/{k}"]
        x, y = np.array(
            [[row[a]["observed"], row[a]["gamma"]] for a in ("earlier", "nominal")]
        ).T
        col = red if k % 2 else blue
        left.plot(x, y, color=col, lw=1)
        for i, face in enumerate((col, "white")):
            left.scatter(
                x[i], y[i], s=35, facecolor=face, edgecolor=col, zorder=4, lw=1.5
            )
        left.annotate(
            str(k),
            (x[0], y[0]),
            xytext=(-9 if k in (2, 3) else 9, 7),
            textcoords="offset points",
            ha="center",
            weight="bold",
            color=col,
        )
    left.set(
        xlim=(-2, 13),
        ylim=(3581, 3604),
        xlabel="Apparent orbital deformation (ppm)",
        ylabel="Clock delay (µs)",
    )
    left.ticklabel_format(useOffset=False)
    left.text(
        0.025,
        0.94,
        "Shading  39%, 86%, 98% contours",
        transform=left.transAxes,
        fontsize=9.5,
    )
    z = records["alternate/2"]["earlier"]
    x = np.arange(401) / 20
    curves = epochs.sky()[:5, :401] + z["decay"]
    right.fill_between(x, curves.min(0), curves.max(0), color="#dfefec")
    right.plot(x, curves[0], lw=2, color=blue)
    right.axhspan(-5286, -5284, color="#e7ac39", alpha=0.7)
    for j, name in enumerate(epochs.MARKERS):
        d = epochs.records.sightline()["markers"][name]["kpc"]
        y = z["decay"] + epochs.sky()[0, 401 + j]
        right.scatter(d, y, color=red, zorder=4, s=36)
        right.annotate(
            name,
            (d, y),
            ha="right" if j == 2 else "center",
            xytext=(0, -16 if j == 1 else 8),
            textcoords="offset points",
            weight="bold",
            fontsize=9,
            color=red,
        )
    right.set(
        xlim=(0, 20),
        xticks=[0, 5, 10, 15, 20],
        ylim=(-5304, -5249),
        xlabel="Assumed distance (kpc)",
        ylabel="Apparent period change (fs/s)",
    )
    right.text(
        0.022,
        0.94,
        "Geometry 2, earlier shape calibration",
        transform=right.transAxes,
        fontsize=9.5,
    )
    fig.text(
        0.028,
        0.088,
        "Filled points use the earlier timing shape. Open points use the later one.\nNumbers identify the four polarization solutions from Cameron et al.",
        fontsize=9.2,
        linespacing=1.5,
    )
    fig.text(
        0.535,
        0.088,
        "Gold marks the overlap of both two-error intervals. Green shows the\nproper-motion sensitivity. Red points use dispersion distances.",
        fontsize=9.2,
        linespacing=1.5,
    )
    fig.text(
        0.028,
        0.015,
        "Singha et al. (2026), Fig. 4 and Table 2    •    Cameron et al. (2023), Tables 3 and 4    •    Smooth supported 12 km star, alternating exterior, nominal Galactic potential",
        fontsize=8.5,
        color=gray,
    )
    for fmt in ("png", "svg"):
        fig.savefig(BUILD / ("j1757." + fmt), dpi=140)


if __name__ == "__main__":
    main()
