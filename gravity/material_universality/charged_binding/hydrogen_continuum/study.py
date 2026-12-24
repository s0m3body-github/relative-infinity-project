"""Reproduce the spectral bounds and laboratory dipole strengths from the archived rows."""

import argparse
import json
from pathlib import Path

from gravity.quantum_exchange.hydrogen_source.atom import ALPHA, C, H

from .atomic import MU, stobbe
from .records import (
    LAB_EDGE,
    blind_gain,
    lab_controls,
    lab_report,
    laboratory,
    profiles,
    solar,
    solar_report,
)


def figure(path, sky, lab):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MultipleLocator

    fig, (sun, shock) = plt.subplots(2, 1, figsize=(8.5, 6.6), layout="constrained")
    colors = ("#245989", "#ad4b25")
    for color, record in zip(colors, sky["quiet_sun"], strict=True):
        pairs = [
            (x, y / record["blue_band_mean"])
            for x, y in profiles()[record["profile"]]
            if 907.8 <= x <= 917.6
        ]
        x, y = zip(*pairs, strict=True)
        sun.plot(x, y, color=color, lw=1.5, label=record["date"])
        bound = record["bound_A"]
        ix = min(range(len(x)), key=lambda i: abs(x[i] - bound))
        sun.scatter(x[ix], y[ix], s=28, facecolor="white", edgecolor=color, zorder=4)
    sun.axvspan(909.5, 910.5, color="#87bea4", alpha=0.32, label="Published continuum band")
    sun.axvline(float(LAB_EDGE), color="0.35", ls="--", lw=1, label="Laboratory series limit")
    sun.set(
        xlim=(907.8, 917.6),
        xlabel="Observed vacuum wavelength (Å)",
        ylabel="Radiance / mean in blue band",
        title="Hydrogen in two quiet-Sun spectra",
    )
    sun.xaxis.set_major_locator(MultipleLocator(1))
    sun.legend(ncol=2, fontsize=8, frameon=False, loc="lower left")
    data = sorted(lab, key=lambda r: r["wavelength_A"])
    x = [r["wavelength_A"] for r in data]
    y = [100 * (r["finite_Mb"] - r["observed_Mb"]) / r["finite_Mb"] for r in data]
    shock.axhspan(-20, 20, color="#94acc1", alpha=0.22)
    shock.axhline(0, color="0.40", lw=0.8)
    shock.scatter(x, y, color=colors[0], s=25)
    shock.annotate("712 Å", xy=(712, min(y)), xytext=(720, -24), fontsize=8, color=colors[0])
    shock.set(
        xlim=(596, 920),
        ylim=(-27, 24),
        xlabel="Incident vacuum wavelength (Å)",
        ylabel="(Prediction − measured)\n/ prediction (%)",
        title="Laboratory photoionization of neutral hydrogen",
    )
    for a in (sun, shock):
        a.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=165)
    plt.close(fig)


def run(out, plot=False):
    out.mkdir(parents=True, exist_ok=True)
    sky, lab = solar(), laboratory()
    gross_edge = 2 * H * 10**10 / (MU * C * ALPHA**2)
    result = {
        "solar": sky,
        "laboratory": lab,
        "blind_threshold_gain": str(blind_gain()),
        "gross_coulomb_edge_A": float(gross_edge),
        "max_gross_edge_change_Mb": max(
            abs(stobbe(gross_edge / r["wavelength_A"] - 1) - r["stobbe_Mb"]) for r in lab
        ),
        "solar_report": solar_report(),
        "lab_report": lab_report(),
        "lab_controls": lab_controls(),
    }
    (out / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if plot:
        figure(out / "spectra-and-absorption.png", sky, lab)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--plot", action="store_true")
    args = p.parse_args()
    run(args.out, args.plot)
