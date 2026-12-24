"""Plot reserved Gemini fluxes and the conditional two-velocity observation design."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


def draw(out):
    with (out / "cycle-predictions.csv").open() as stream:
        rows = [
            r
            for r in csv.DictReader(stream)
            if r["sample"] == "held" and r["band"] == "g"
        ]
    phase, obs, model = (
        np.array([float(r[k]) for r in rows])
        for k in ("phase", "relative_flux", "roche/free")
    )
    fig, (flux, cost) = plt.subplots(1, 2, figsize=(11.2, 4.2), layout="constrained")
    flux.scatter(phase, obs, s=17, color="#186a86", alpha=0.7, label="Recorded flux")
    flux.scatter(
        phase,
        model,
        s=18,
        marker="_",
        color="#952a36",
        label="Prediction from other cycles",
    )
    flux.set(
        xlabel="Orbital phase", ylabel="Flux / training median", xlim=(-0.13, 0.85)
    )
    flux.set_title("Reserved Gemini exposures in g", loc="left", weight="bold")
    flux.legend(loc="lower right", frameon=False, fontsize=9)
    colors = ("#275787", "#b6511c")
    for case, style in (("roche", "-"), ("free_modulation", "--")):
        rows = json.loads((out / (case + "-design.json")).read_text())
        rows = [
            r for r in rows if r["primary_sd_kms"] == 5 and r["target_kms"] is not None
        ]
        for law, color in zip(("reference", "candidate"), colors):
            cost.plot(
                [r["target_kms"] for r in rows],
                [r["clock"][law]["cost"] for r in rows],
                style,
                color=color,
                marker=".",
                lw=1.8,
            )
    cost.set(
        xlabel="Hypothetical faint-star speed (km/s)",
        ylabel="Increase in weighted squared residual",
        xlim=(303, 360),
        ylim=(-0.8, 31),
    )
    cost.set_title("Cost of reaching the observed decay", loc="left", weight="bold")
    handles = [
        Line2D([], [], color=c, lw=2, label=s)
        for c, s in zip(colors, ("Prompt GR", "Hajduch load rule"))
    ]
    handles += [
        Line2D([], [], color=".3", linestyle=s, label=name)
        for s, name in (("-", "Roche brightness"), ("--", "Free tidal modulation"))
    ]
    cost.legend(handles=handles, frameon=False, fontsize=9)
    for ax in (flux, cost):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#d6dbe0", alpha=0.6)
        ax.set_axisbelow(True)
    fig.savefig(out / "eclipse-and-velocity.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    draw(parser.parse_args().out)
