"""Held-out Rabi frequency residuals on the direct chip image."""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from .closure import compare, grid, readings


def draw(out):
    positions = grid(readings())
    results = {k: [compare(r, k) for r in positions] for k in ("plus_x", "pi_z")}
    fig, axes = plt.subplots(
        1, 2, figsize=(8.7, 4.3), layout="constrained", sharex=True, sharey=True
    )
    maximum = max(
        abs(v["prediction_khz"] - v["observed_khz"])
        for scores in results.values()
        for v in scores
        if v and v["prediction_khz"] is not None and v["observed_khz"] is not None
    )
    for ax, k, name in zip(
        axes,
        results,
        ("Circular transition, x bias", "Longitudinal transition, z bias"),
        strict=True,
    ):
        residuals = []
        valid = []
        for row, score in zip(positions, results[k], strict=True):
            x, z = 2.7 * (52 - row["col"]), 2.7 * (row["row"] - 52)
            if score is None or score["observed_khz"] is None:
                ax.scatter(x, z, s=94, color="0.85", marker="s")
            elif score["prediction_khz"] is None:
                ax.scatter(x, z, s=58, color="black", marker="x")
            else:
                valid.append((x, z))
                residuals.append(score["prediction_khz"] - score["observed_khz"])
        x, z = np.array(valid).T
        im = ax.scatter(
            x,
            z,
            s=92,
            marker="s",
            c=residuals,
            cmap="RdBu_r",
            vmin=-maximum,
            vmax=maximum,
        )
        ax.set(title=name, xlabel="Chip x (µm)", aspect="equal", ylim=(26, 93))
    axes[0].set_ylabel("Distance z (µm)")
    fig.colorbar(im, ax=axes, label="Predicted − measured (kHz)", shrink=0.74)
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="s",
                color="0.85",
                ls="",
                label="Missing or clipped field",
            ),
            Line2D(
                [],
                [],
                marker="x",
                color="black",
                ls="",
                label="Negative predicted square",
            ),
        ],
        loc="outside lower center",
        ncol=2,
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw(Path("build/rubidium-chip/forecasts.png"))
