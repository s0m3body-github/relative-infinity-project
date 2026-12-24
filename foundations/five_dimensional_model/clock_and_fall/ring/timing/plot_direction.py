"""Draw the clock placements and plot the measured phase intervals from Brain."""

import json
from pathlib import Path

from .directional_bound import enclosure


IDS = ("143d6ca3259d4d4e880e744ad99a08a6", "41434c12d31045c683919c589eddedb8")


def main():
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Ellipse
    import numpy as np

    root = Path("build/brain-compute")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), sharex=True, layout="constrained")
    gains = np.linspace(-0.15, 0.55, 351)
    for ax, job, title in zip(axes, IDS, ("Upper narrow arm at +4.31 cm", "Wide arm at −0.276 cm")):
        receipt = json.loads((root / "results" / (job + ".json")).read_text())
        assert receipt["run"]["id"] == job
        data = receipt["files"]["survey-ball.json"]["data"]
        phases = np.array(
            [
                enclosure(
                    data["coefficients"],
                    gain,
                    data["scalar_error_rad"],
                    data["directional_error_rad"],
                )
                for gain in gains
            ]
        )
        y, width = data["observed"], 2 * data["statistical_se"]
        ax.axhspan(
            y - width,
            y + width,
            facecolor="#e8ad53",
            alpha=0.48,
            label="Measured ±2 statistical errors",
        )
        ax.axhline(y, color="#975c0a", lw=1.1)
        ax.fill_between(
            gains,
            phases[:, 0],
            phases[:, 1],
            facecolor="#427985",
            alpha=0.47,
            label="Prediction over the 5 mm ball",
        )
        ax.axvline(0.18, color="#40394a", linestyle="--", lw=1.2, label="Coupling 0.18")
        ax.set(title=title, xlabel="Directional coupling λ", xlim=(gains[0], gains[-1]))
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.15)
    axes[0].set_ylabel("Phase in archive units (rad, narrow arm ×13)")
    axes[1].legend(loc="upper left", fontsize=8, facecolor="white", framealpha=1, edgecolor="none")
    fig.savefig(root / "stanford-direction.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(8.6, 4), layout="constrained")
    for ax, title in zip(axes, ("Circular wire, viewed face-on", "Hollow spherical shell")):
        ax.set(aspect="equal", xlim=(-1.23, 1.23), ylim=(-1.22, 1.17), title=title)
        ax.axis("off")
        ax.add_patch(Circle((0, 0), 1, fill=False, lw=4, edgecolor="#506d76"))
        ax.scatter([0, 0.5], [0, 0], s=[42, 42], color=["#303a3e", "#ab542c"], zorder=4)
        ax.annotate(
            "At centre\nzero pull",
            (0, 0),
            (-0.62, -0.54),
            ha="center",
            arrowprops=dict(arrowstyle="-", color="#737373"),
            fontsize=9,
        )
    axes[0].annotate(
        "",
        (0.91, 0),
        (0.51, 0),
        arrowprops=dict(arrowstyle="-|>", mutation_scale=16, color="#ab542c", lw=2),
    )
    axes[0].text(0.41, 0.21, "At half radius\npull toward wire", ha="center", fontsize=9)
    axes[1].add_patch(Ellipse((0, 0), 2, 0.5, fill=False, color="#81959b", ls=":", lw=1, zorder=0))
    axes[1].add_patch(Ellipse((0, 0), 0.78, 2, fill=False, color="#81959b", ls=":", lw=1, zorder=0))
    axes[1].annotate(
        "At half radius\nzero pull",
        (0.5, 0),
        (0.38, 0.39),
        ha="center",
        arrowprops=dict(arrowstyle="-", color="#737373"),
        fontsize=9,
    )
    fig.suptitle("Identical mass, radius and central clock load", fontsize=13)
    fig.savefig(root / "ring-and-shell.png", dpi=180)


if __name__ == "__main__":
    main()
