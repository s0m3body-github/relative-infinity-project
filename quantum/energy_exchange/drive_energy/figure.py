"""Plot the measured pulse energies and reconstructed predictions."""

import csv

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

from . import reference
from .analyse import BRANCHES, HERE


def main():
    with (HERE / "comparisons.csv").open() as f:
        data = list(csv.DictReader(f))
    with (HERE / "authors_curves.csv").open() as f:
        curves = [r for r in csv.DictReader(f) if r["branch"] == "e"]
    x = [i / 40 for i in range(241)]
    predicted = [reference.predict(v) for v in x]
    fig, axes = plt.subplots(
        3,
        1,
        figsize=(7.1, 6.4),
        sharex=True,
        gridspec_kw={"height_ratios": [1, 1.3, 1.3]},
        layout="constrained",
    )
    for i, (axis, key, title) in enumerate(
        zip(
            axes,
            BRANCHES,
            ("All runs", "Ground readout", "Excited readout"),
            strict=True,
        )
    ):
        rows = [r for r in data if r["branch"] == key]
        axis.axhline(0, lw=0.7, color="#9baca9")
        axis.plot(
            x, [r[i] for r in predicted], color="#136861", lw=1.7, label="Circuit QED"
        )
        axis.scatter(
            [float(r["angle_pi"]) for r in rows],
            [float(r["finite"]) for r in rows],
            s=18,
            marker="x",
            lw=0.8,
            color="#136861",
            label="Finite exchange",
        )
        axis.scatter(
            [float(r["angle_pi"]) for r in rows],
            [float(r["measured"]) for r in rows],
            s=19,
            facecolor="white",
            edgecolor="#242d36",
            lw=1,
            label="Measured",
        )
        if key == "e":
            axis.plot(
                [float(r["angle_pi"]) for r in curves],
                [float(r["authors_curve_photons"]) for r in curves],
                color="#b86827",
                ls="--",
                lw=1.3,
                label="Authors’ plotted prediction",
            )
            axis.legend(
                frameon=False, loc="lower left", fontsize=8, handles=[axis.lines[-1]]
            )
        axis.set_title(title, loc="left", fontsize=10, fontweight="bold")
        axis.spines[["right", "top"]].set_visible(False)
        axis.set_xlim(0, 6)
        axis.xaxis.set_major_locator(MultipleLocator(1))
    axes[0].legend(frameon=False, loc="lower right", ncols=3, fontsize=8)
    axes[-1].set_xlabel("Calibrated qubit rotation (multiples of π)")
    fig.supylabel("Outgoing minus mean incident photon number", fontsize=10)
    fig.savefig(HERE / "pulse_energy.svg")
    plt.close(fig)


if __name__ == "__main__":
    main()
