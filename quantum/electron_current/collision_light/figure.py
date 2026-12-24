"""Plot the measured ratios, polarized light and lifetime on their experimental scales."""

import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from . import records
from .readout import DATA


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    opt = parser.parse_args()
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "savefig.dpi": 180,
        }
    )
    fig, axes = plt.subplots(
        1, 3, figsize=(12, 3.8), width_ratios=(1.03, 1.14, 1), layout="constrained"
    )
    finite, reference, obs = "#00736e", "#805596", "#212834"
    ax = axes[0]
    rat = records.collision("ratio")["comparison"]["points"]
    angles = [30, 45, 60]
    for energy, points, m in [(100, rat[:3], "o"), (200, rat[3:], "s")]:
        ax.errorbar(
            angles,
            [p["observed"] for p in points],
            yerr=[p["observed_se"] for p in points],
            fmt=m,
            color=obs,
            capsize=3,
        )
        ax.plot(angles, [p["hajduch"] for p in points], color=finite, lw=2)
        ax.plot(
            angles, [p["standard"] for p in points], color=reference, ls="--", lw=1.6
        )
        ax.text(
            29, [p["observed"] for p in points][0] + 2.6, f"{energy} eV", fontsize=9
        )
    ax.set(
        title="Electron scattering",
        xlabel="Scattering angle (degrees)",
        ylabel="Elastic / excitation cross section",
        xticks=angles,
        xlim=(25, 65),
        ylim=(6, 41),
    )
    ax = axes[1]
    stokes = records.rows(DATA / "stokes_2004.csv")
    xxx = [int(r["angle"]) for r in stokes]
    ax.errorbar(
        xxx,
        [float(r["p3"]) for r in stokes],
        yerr=[float(r["se_p3"]) for r in stokes],
        fmt="o",
        ms=4,
        capsize=3,
        color=obs,
    )
    xx = range(3, 42)
    ax.plot(xx, [records.prediction(54.4, a)["p3"] for a in xx], color=finite, lw=2)
    ax.plot(
        xxx,
        [float(r["p3"]) for r in records.rows(DATA / "ccc_2004.csv")],
        color=reference,
        ls="--",
        lw=1.6,
    )
    ax.axhline(0, color="#9da4ac", lw=0.8)
    ax.set(
        title="Photon handedness at 54.4 eV",
        xlabel="Scattering angle (degrees)",
        ylabel="Reduced circular Stokes parameter",
        ylim=(-0.90, 0.06),
        xlim=(0, 43),
    )
    ax = axes[2]
    points = records.lifetime()["comparison"]["points"]
    ax.errorbar(
        [p["observed"] for p in points],
        range(3),
        xerr=[p["observed_se"] for p in points],
        fmt="o",
        color=obs,
        capsize=3,
    )
    ax.axvline(points[0]["hajduch"], color=finite, lw=3)
    ax.axvline(points[0]["standard"], color=reference, ls="--", lw=1.4)
    ax.set(
        title="Hydrogen 2p lifetime",
        xlabel="Lifetime (ns)",
        yticks=range(3),
        yticklabels=["Bickel–Goodman", "Chupp et al.", "Kelley"],
        ylim=(2.65, -0.65),
        xlim=(1.528, 1.618),
    )
    for ax in axes:
        ax.grid(axis="y", alpha=0.15)
    handles = [
        Line2D([], [], marker="o", color=obs, lw=0, label="Published measurement"),
        Line2D([], [], color=finite, lw=2, label="24-orbital calculation"),
        Line2D(
            [],
            [],
            color=reference,
            ls="--",
            label="Standard reference for each experiment",
        ),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncols=3, frameon=False)
    opt.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(opt.out, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
