"""Plot the measured force amplitudes and the independent-period cross-arm control."""

import argparse
from pathlib import Path

from . import records
from .model import nominal
from .packet import decode, encode
from .study import optical_rows


def draw(path):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(
        1, 3, figsize=(11.2, 3.8), width_ratios=(1, 1, 1.35), layout="constrained"
    )
    dark, teal, ochre = "#233847", "#007c82", "#a25412"
    for ax, h, title in zip(
        axes[:2], (2, 3), ("Two tugs per turn", "Three tugs per turn"), strict=True
    ):
        readings = [
            r
            for r in records.rows("forces.csv")
            if int(r["harmonic"]) == h and r["force_pN"]
        ]
        ax.errorbar(
            [float(r["spin_Hz"]) for r in readings],
            [float(r["force_pN"]) for r in readings],
            yerr=[float(r["quoted_pN"]) for r in readings],
            fmt="o",
            ms=4,
            color=dark,
            capsize=3,
        )
        p, err = records.PUBLISHED[h]
        ax.axhspan(p - err, p + err, color=ochre, alpha=0.11)
        ax.axhline(p, ls="--", color=ochre, lw=1.5)
        ax.axhline(float(sum(decode(encode(nominal()), h)) / 2), color=teal, lw=2)
        ax.set(
            title=title,
            xlabel="Rotor speed (turns/s)",
            ylabel="Peak force (pN)",
            xlim=(3.7, 10),
        )
    axes[0].legend(
        handles=[
            Line2D([], [], color=teal, label="Two bytes"),
            Line2D([], [], color=ochre, ls="--", label="Published model"),
        ],
        loc="lower right",
        fontsize=8,
        frameon=False,
    )
    ax = axes[2]
    points = sorted(optical_rows(), key=lambda r: r["frequency"])
    ax.errorbar(
        [p["frequency"] for p in points],
        [100 * p["observed"] for p in points],
        yerr=[100 * p["se"] for p in points],
        fmt="o",
        ms=4,
        color=dark,
        capsize=3,
        label="Measured",
    )
    ax.axhline(0, color=ochre, ls="--", lw=1, label="Published model")
    for h in (2, 3):
        group = [p for p in points if p["harmonic"] == h]
        ax.plot(
            [p["frequency"] for p in group],
            [100 * p["coarser_difference"] for p in group],
            ":",
            lw=1.6,
            color=teal,
            label="Leading moments" if h == 2 else None,
        )
        ax.plot(
            [p["frequency"] for p in group],
            [100 * p["fine_difference"] for p in group],
            "-",
            lw=1.8,
            color=teal,
            label="With shape correction" if h == 2 else None,
        )
    ax.set(
        title="Light on Y and gravity on X",
        xlabel="Force frequency (Hz)",
        ylabel="Optical minus gravity response (%)",
        ylim=(-1.9, 3.0),
    )
    ax.legend(loc="lower left", ncol=2, fontsize=7.4, frameon=False, columnspacing=0.8)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.14)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    draw(parser.parse_args().out)
