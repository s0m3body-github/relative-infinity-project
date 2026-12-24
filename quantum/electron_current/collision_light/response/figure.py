"""Draw the direct 1987 ratio and the separately calibrated 100 eV excitation data."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from . import mixture, reproduce, redistribution
from .. import records, readout


def draw(output):
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(10.5, 4.35), width_ratios=(1.03, 1), layout="constrained"
    )
    fig.patch.set_facecolor("white")
    styles = [("#16696d", "o"), ("#bc561f", "s"), ("#758398", "^")]
    for i, ((name, path), (color, marker)) in enumerate(
        zip(reproduce.TARGETS, styles, strict=True)
    ):
        ratio = records.collision("ratio", path)["comparison"]["points"]
        left.scatter(
            [j + (i - 2) * 0.10 for j in range(6)],
            [p["hajduch_minus_observed"] / p["observed_se"] for p in ratio],
            label=("24 orbitals", "34 orbitals", "36 orbitals")[i],
            s=34,
            color=color,
            marker=marker,
            zorder=3,
        )
    updated, result = redistribution.fitted_model()
    left.scatter(
        [j + 0.10 for j in range(6)],
        [p["signed_candidate_errors"] for p in result["ratios"]],
        label="34 calibrated",
        color="#6c3e80",
        marker="D",
        s=29,
        zorder=3,
    )
    left.scatter(
        [j + 0.20 for j in range(6)],
        [p["standard_minus_observed"] / p["observed_se"] for p in ratio],
        label="1990 optical",
        s=32,
        color="#25282c",
        marker="x",
        zorder=3,
    )
    left.axhspan(-3, 3, color="#e7efec", zorder=0)
    left.axhline(0, color="#989fa5", lw=0.8)
    left.axvline(2.55, color="#bbc1c4", lw=0.7)
    left.set(
        xticks=range(6),
        xticklabels=["30°", "45°", "60°"] * 2,
        ylabel="Prediction minus observation (quoted errors)",
        xlabel="Electron scattering angle",
        title="1987 elastic / excitation ratio",
    )
    left.text(0.24, 0.055, "100 eV", transform=left.transAxes, ha="center")
    left.text(0.77, 0.055, "200 eV", transform=left.transAxes, ha="center")
    left.set_ylim(min(-4, left.get_ylim()[0]), max(4.4, left.get_ylim()[1]))
    left.legend(
        frameon=False,
        fontsize=8,
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.35),
    )
    old = next(
        r
        for r in records.collision("excitation")["comparison"]["points"]
        if r["setting"] == "100 eV, 60 deg"
    )
    new = next(r for r in mixture.measurements() if r["angle_deg"] == 60)
    for y, central, lo, hi in [
        (4, old["observed"], old["observed_se"], old["observed_se"]),
        (
            3,
            new["observed"],
            new["observed"] - new["lower"],
            new["upper"] - new["observed"],
        ),
    ]:
        right.errorbar(
            1000 * central,
            y,
            xerr=[[1000 * lo], [1000 * hi]],
            fmt="o",
            ms=6,
            color="#151c22",
            capsize=4,
        )
    for y, (name, path), (color, marker) in zip(
        (2, 1.5, 1), reproduce.TARGETS, styles, strict=True
    ):
        right.scatter(
            1000 * records.prediction(100, 60, path)["excitation"],
            y,
            s=40,
            marker=marker,
            color=color,
        )
    right.scatter(
        1000 * readout.intensities(updated, 100, 60)["excitation"],
        0.5,
        color="#6c3e80",
        marker="D",
        s=33,
    )
    right.scatter(1000 * old["standard"], 0, color="#25282c", marker="x", s=38)
    right.set(
        yticks=[4, 3, 2, 1.5, 1, 0.5, 0],
        yticklabels=[
            "Williams & Willis",
            "Khakoo et al.",
            "24 orbitals",
            "34 orbitals",
            "36 orbitals",
            "34 calibrated",
            "1990 optical",
        ],
        ylim=(-0.4, 4.55),
        xlabel="Excitation cross section (10⁻³ Bohr radii²/sr)",
        title="100 eV, 60° absolute excitation",
    )
    right.grid(axis="x", color="#d8dfe0", lw=0.7)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
    fig.savefig(output, dpi=175, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    draw(p.parse_args().output)
