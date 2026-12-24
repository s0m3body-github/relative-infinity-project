"""Plot the two laboratory readings that exclude a common rotation."""

import argparse
from math import tan
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from ... import readout
from . import certificate, measurements, transfer


def draw(output):
    run = readout.archive(transfer.TARGET)
    modes = transfer.directions(run)
    p20 = transfer.curve(run, 54.4, 20, "two_p", modes)
    trace, coherence = certificate.spectral_polynomials(run, modes, 30)
    check = certificate.exclusion()
    alpha = [i / 2000 for i in range(-60, 251)]
    x = [tan(v / 2) for v in alpha]
    fig, axes = plt.subplots(
        2, 1, sharex=True, figsize=(7.1, 5.6), layout="constrained"
    )
    data = [
        (
            list(map(p20.value, alpha)),
            check["p20_band"],
            check["p20_reference"],
            "20° electron count in 2p",
            "Cross section ($a_0^2$/sr)",
        ),
        (
            [transfer._poly(coherence, t) / transfer._poly(trace, t) for t in x],
            check["real30_band"],
            check["real30_reference"],
            "30° photon correlation",
            "Real coherence",
        ),
    ]
    model = measurements.PROFILES["orbital"](
        run, measurements.calibration()["observed"], 54.4
    )
    for ax, (y, band, ref, title, unit) in zip(axes, data, strict=True):
        ax.axhspan(*band, color="#c6e5d6")
        ax.axhline(ref, color="#38674c", ls="--", lw=1.4)
        ax.plot(alpha, y, color="#1f416d", lw=2.2)
        ax.axvline(model, color="#ae6324", ls=":", lw=1.7)
        ax.set_title(title, loc="left", fontsize=12)
        ax.set_ylabel(unit)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylim(0.62, 1.30)
    axes[1].set_ylim(0.133, 0.24)
    axes[1].set_xlim(alpha[0], alpha[-1])
    axes[1].set_xlabel("Common return angle at 54.4 eV (radians)")
    axes[0].legend(
        handles=[
            Patch(facecolor="#c6e5d6", label="Measured ±2 quoted errors"),
            Line2D([], [], color="#1f416d", label="Varying the return"),
            Line2D([], [], color="#38674c", ls="--", label="Published reference"),
            Line2D([], [], color="#ae6324", ls=":", label="Orbital prediction"),
        ],
        loc="upper left",
        ncol=2,
        fontsize=8,
        frameon=False,
    )
    fig.savefig(output, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    draw(p.parse_args().output)
