"""Plot signed residuals against each side of the measured 50 eV error bars."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from . import heldout


def plot(destination):
    p = heldout.report()["comparison"]["points"]
    angle = [int(v["setting"].split(", ")[1].split()[0]) for v in p]
    fig, ax = plt.subplots(figsize=(8, 3.8), layout="constrained")
    ax.axhspan(-2, 2, color="#e7eee7", label="Two measured errors")
    ax.axhline(0, color="#626b68", linewidth=0.7)
    ax.scatter(
        angle,
        [v["signed_hajduch_bars"] for v in p],
        s=28,
        c="#943f24",
        marker="o",
        label="Finite two-contact return",
    )
    ax.scatter(
        angle,
        [v["signed_standard_bars"] for v in p],
        s=32,
        c="#225c86",
        marker="x",
        label="Published close coupling",
    )
    ax.set(
        xlabel="Electron scattering angle (degrees)",
        ylabel="Prediction minus measurement\n(plotted errors)",
        xlim=(5, 130),
        ylim=(-2.3, 4.7),
    )
    ax.legend(loc="lower center", ncol=3, fontsize=8, frameon=False)
    for edge in ("top", "right"):
        ax.spines[edge].set_visible(False)
    fig.savefig(destination, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    plot(parser.parse_args().output)
