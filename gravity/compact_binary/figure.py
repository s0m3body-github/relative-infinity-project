"""Plot the Kepler fixture and its phase-resolved power balance for the report."""

import argparse
from fractions import Fraction as F
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "rip-compact-binary"
import matplotlib.pyplot as plt
import numpy as np

from .binary import ECC, HERE, orbit


def draw(out):
    # Rational half-angle parameter gives exact source records before drawing.
    samples = []
    for sign in (-1, 1):
        for j in range(72):
            t = F(j, 72 - j)
            c = (1 - t * t) / (1 + t * t)
            s = sign * 2 * t / (1 + t * t)
            samples.append((float(np.arctan2(float(s), float(c))), orbit(c, s)))
    samples.extend((phase, orbit(F(-1), F(0))) for phase in (-np.pi, np.pi))
    samples.sort(key=lambda pair: pair[0])
    phi = np.array([a for a, _ in samples])
    r = np.array([float(row["r"]) for _, row in samples]) / 10000
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.6), layout="constrained")
    for sign, name, col in [(1, "Body A", "#156668"), (-1, "Body B", "#a14632")]:
        left.plot(
            sign * r * np.cos(phi) / 2,
            sign * r * np.sin(phi) / 2,
            color=col,
            label=name,
        )
        left.scatter([sign * (1 - float(ECC)) / 2], [0], s=22, color=col)
    left.scatter([0], [0], s=14, color="#333333", marker="+")
    left.set(
        aspect="equal",
        xlabel="x / semimajor separation",
        ylabel="y / semimajor separation",
        title="Local tides peak at the marked events",
    )
    left.legend(frameon=False, fontsize=8)
    peak = max(float(row["power"]) for _, row in samples)
    for key, sign, label, col in [
        ("power", 1, "Outgoing wave power", "#156668"),
        ("mechanical_rr_power", -1, "Mechanical loss rate", "#a14632"),
    ]:
        right.plot(
            phi * 180 / np.pi,
            [sign * float(row[key]) / peak for _, row in samples],
            color=col,
            label=label,
        )
    right.axhline(0, color="#aaaaaa", lw=0.7)
    right.set(
        xlabel="True anomaly (degrees from pericenter)",
        ylabel="Power / peak outgoing power",
        title="Balance includes near-field energy",
    )
    right.legend(frameon=False, fontsize=8)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / "balance.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    draw(p.parse_args().out)
