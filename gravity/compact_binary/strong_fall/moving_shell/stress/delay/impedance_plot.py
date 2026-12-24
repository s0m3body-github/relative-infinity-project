"""Plot the measured eclipse interval against forecasts at fixed optical velocity and shape."""

import argparse
from pathlib import Path

from . import impedance_records as study


def main():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    report = study.eclipse()
    period = report["nominal"]["period_s"]
    mass = [0.217 + 0.060 * i / 180 for i in range(181)]
    limits = [[study.optical_orbit(period, m, spin) for m in mass] for spin in (0, 1)]
    fig, ax = plt.subplots(figsize=(8.4, 4.9), layout="constrained")
    observed = report["metrics"]
    ax.axhspan(
        observed["observed_low"],
        observed["observed_high"],
        color="#889387",
        alpha=0.25,
        label="Eclipse timing interval",
    )
    for key, label, color, style in (
        ("quarter", "Fixed quarter delay", "#986027", ":"),
        ("candidate", "Delay set by stellar loads", "#12605b", "-"),
        ("reference", "Prompt GR", "#345a9d", "--"),
    ):
        sides = [[row[key] * 1e12 for row in rows] for rows in limits]
        ax.fill_between(mass, *sides, color=color, alpha=0.16)
        ax.plot(mass, sides[0], style, color=color, lw=1.8, label=label)
        ax.plot(mass, sides[1], style, color=color, lw=1.3)
    cut = report["primary_mass_cut"]["mass"]
    ax.axvline(cut, color="#333333", lw=1, ls=":")
    ax.set_xticks([0.22, 0.23, 0.24, 0.247, cut, 0.265, 0.275])
    ax.set_xlim(mass[0], mass[-1])
    ax.set_xlabel("Primary white-dwarf mass (solar masses)")
    ax.set_ylabel("Orbital period change ($10^{-12}$ s/s)")
    ax.set_title(
        "J0651 at the measured primary velocity and eclipse geometry",
        loc="left",
        weight="bold",
    )
    ax.grid(axis="y", alpha=0.2)
    ax.spines[["top", "right"]].set_visible(False)
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="outside lower center",
        ncol=2,
        frameon=False
    )
    fig.savefig(args.out / "optical-mass.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main()
