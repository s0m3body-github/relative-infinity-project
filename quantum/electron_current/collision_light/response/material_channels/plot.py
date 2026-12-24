"""Draw the orbital strengths allowed by the two Williams readings at 100 degrees."""

import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .model import DATA, HERE


def draw():
    row = next(
        r
        for r in json.loads((DATA / "orbital-bands.json").read_bytes())
        if r["angle"] == 100
    )
    total, width = row["sum_observed"] * 1000, row["sum_two_sd"] * 1000
    ratio, err = row["ratio_observed"], row["ratio_two_sd"]

    def point(t, r):
        return t * r / (1 + r), t / (1 + r)

    corners = [
        point(t, r)
        for t, r in (
            (total - width, ratio - err),
            (total + width, ratio - err),
            (total + width, ratio + err),
            (total - width, ratio + err),
        )
    ]
    fig, ax = plt.subplots(figsize=(7.1, 4.7), layout="constrained")
    ax.fill(*zip(*corners), color="#b6dfcf", edgecolor="#217353", linewidth=1.5)
    ax.scatter(*point(total, ratio), marker="+", color="#174c3a", s=85)
    ax.annotate(
        "Measured sum and ratio",
        point(total, ratio),
        xytext=(-3, -18),
        textcoords="offset points",
        ha="center",
        color="#174c3a",
    )
    models = row["alternatives"]
    for key, label, colour, offset in (
        ("material", "Finite reciprocal contact", "#006795", (6, 6)),
        ("cco", "1990 optical", "#765090", (7, 0)),
        ("pecs", "2006 PECS", "#b56b00", (-7, -17)),
        ("kingston", "1976 close coupling", "#404954", (5, 6)),
    ):
        x, y = point(1000 * models[key]["summed"], models[key]["ratio"])
        ax.scatter(x, y, s=48, color=colour, zorder=3)
        ax.annotate(
            label, (x, y), xytext=offset, textcoords="offset points", color=colour
        )
    ax.set(
        xlabel=r"Excitation to 2s  ($10^{-3}\,a_0^2$/sr)",
        ylabel=r"Excitation to 2p  ($10^{-3}\,a_0^2$/sr)",
        xlim=(2.0, 5.25),
        ylim=(1.58, 3.22),
        title="Hydrogen at 54.4 eV and 100°",
    )
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(alpha=0.15)
    fig.savefig(HERE / "orbital-split.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    draw()
