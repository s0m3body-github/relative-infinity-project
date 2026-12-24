"""Signed residuals for both resolved orbitals on the independent Williams apparatus."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from . import measurements


def render(path):
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True, layout="constrained")
    report = measurements.resolved()
    styles = [
        ("signed_hajduch_bars", "Finite pair contact", "#9e481b", "o", -2.5),
        ("signed_standard_bars", "Wang", "#165690", "s", 0),
        ("signed_scholz_bars", "Scholz", "#297263", "^", 2.5),
    ]
    for ax, state in zip(axes, ("2s", "2p"), strict=True):
        ax.axhspan(-1, 1, color="#e9f1f0")
        ax.axhline(0, color="#75818a", linewidth=0.7)
        for key, label, color, marker, shift in styles:
            points = [
                (int(r["setting"].split()[0]), r[key])
                for r in report["comparison"]["points"]
                if r["setting"].endswith(state) and r[key] is not None
            ]
            ax.scatter(
                [x + shift for x, _ in points],
                [z for _, z in points],
                s=33,
                marker=marker,
                color=color,
                label=label,
                zorder=3,
            )
        ax.set(
            title=state,
            xlabel="Scattering angle (degrees)",
            xticks=[10, 40, 60, 80, 100, 120, 140],
            xlim=(3, 148),
            ylim=(-2, 2),
        )
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Prediction minus measurement\n(in side-specific plotted bars)")
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="outside lower center",
        ncols=3,
        frameon=False
    )
    fig.suptitle("Hydrogen excitation at 16.5 eV", fontweight="bold")
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, default=Path(__file__).parent / "resolved-16.png"
    )
    render(p.parse_args().out)
