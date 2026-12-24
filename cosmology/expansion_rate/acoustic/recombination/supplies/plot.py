"""Reproduce the observed sensitivity to scalar abundance and to the present clock phase."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def draw(output):
    root = Path(__file__).parent
    fits = json.loads((root / "oscillator-results.json").read_text())
    profile = json.loads((root / "phase-profile.json").read_text())["H0_profile"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.8, 4.1), layout="constrained")
    ticks = np.arange(3)
    colors = ("#1e4478", "#aa4826")
    for d, dx, color in zip((1, 16), (-0.12, 0), colors, strict=True):
        trial = [fits[f"1e-{i} d={d}"] for i in (31, 30, 29)]
        left.errorbar(
            ticks + dx,
            [t["central"]["omega_phi_h2"] for t in trial],
            [t["external_errors"]["omega_phi_h2"] for t in trial],
            fmt="o",
            capsize=3,
            color=color,
            label=f"Electron coupling d = {d}",
        )
    # Verdiani et al., Table I, DESI + CMB column, uncoupled oscillating matter.
    left.scatter(
        ticks + 0.13,
        [0.00063, 0.00045, 0.00047],
        marker="v",
        color="#455249",
        label="Uncoupled field, 95% upper limit",
    )
    left.set(
        yscale="log",
        ylim=(0.00017, 0.018),
        xlim=(-0.48, 2.52),
        xticks=ticks,
        xticklabels=[r"$10^{-31}$", r"$10^{-30}$", r"$10^{-29}$"],
        xlabel="Assumed field mass (eV)",
        ylabel=r"Present field density  $\Omega_\phi h^2$",
    )
    left.set_title("How much matter remains?", loc="left", weight="bold")
    left.legend(fontsize=8, loc="center right", frameon=False)
    x = [(p["H0"] - 73.50) for p in profile]
    drift = [p["clock_drift_yr"] * 1e17 for p in profile]
    right.axhspan(
        -3.1 - 1.96 * 3.4,
        -3.1 + 1.96 * 3.4,
        color="#d3e4d8",
        label="Measured 95% interval",
    )
    right.axhline(-3.1, color="#457552", lw=1, ls="--")
    right.plot(x, drift, color=colors[1], lw=2, label=r"$10^{-29}$ eV, d = 16")
    right.scatter(
        [0],
        [profile[len(profile) // 2]["clock_drift_yr"] * 1e17],
        color=colors[1],
        s=24,
    )
    right.set(
        xlim=(-0.021, 0.021),
        ylim=(-58, 66),
        xticks=[-0.02, -0.01, 0, 0.01, 0.02],
        xlabel=r"$H_0 - 73.50$  (km/s/Mpc)",
        ylabel=r"Yb$^+$/Cs ratio drift  ($10^{-17}$ per year)",
    )
    right.set_title("What do today's clocks read?", loc="left", weight="bold")
    right.legend(fontsize=8, loc="upper center", ncol=2, frameon=False)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.15)
    fig.savefig(output, dpi=180, bbox_inches="tight")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
