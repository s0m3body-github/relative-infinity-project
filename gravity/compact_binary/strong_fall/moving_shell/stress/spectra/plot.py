"""Draw the optical calibration and the two independent measured observables."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from . import records
from .. import records as binary


def draw(out):
    fit = json.loads((out / "fits.json").read_text())
    with (out / "line-bins.csv").open() as f:
        lines = [r for r in csv.DictReader(f) if r["window"] == "0"]
    wave, data, err, model = [
        np.array([float(r[k]) for r in lines])
        for k in ("air_A", "relative_flux", "se", "fitted_flux")
    ]
    # The plot receives the same summaries as the standalone offline scorer.
    with (out / "galaxy.csv").open() as f:
        reader = csv.reader(f)
        next(reader)
        table = tuple(tuple(map(float, row)) for row in reader)
    sc, di, ga = (
        records.decay_report(True, fit),
        records.decay_report(False, fit),
        records.parallax_report(fit, table),
    )
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 6.6), layout="constrained")
    blue = "#176293"
    red = "#a3472d"
    green = "#236e63"
    ax = axes[0, 0]
    ax.plot(wave, data, ".", color="#8a969d", ms=2.7, label="FORS2 coadd, 25 exposures")
    ax.plot(wave, model, color=blue, lw=1.6, label="Fitted hydrogen atmosphere")
    ax.set(
        title="Hydrogen absorption in the white dwarf",
        ylabel="Relative flux",
        xlabel="Rest wavelength in air (Å)",
    )
    ax.legend(fontsize=8, frameon=False)
    ax = axes[0, 1]
    fits = [fit["primary"]] + [
        fit["controls"][k]
        for k in ("night_1", "night_2", "aperture_8", "quadratic_continuum")
    ]
    for j, f in enumerate(fits):
        ax.errorbar(
            f["log_g"], j, xerr=f["sd_dex"], fmt="o", color=blue, capsize=2, ms=4
        )
    ax.axvline(6.035, color="0.5", ls="--", lw=1, label="Published 2013 central value")
    ax.set(
        yticks=range(5),
        yticklabels=[
            "25 selected",
            "First night",
            "Second night",
            "Wider aperture",
            "Quadratic continuum",
        ],
        xlabel="1D log₁₀ surface gravity (cgs)",
        title="Dependence on optical calibration",
        xlim=(5.65, 6.18),
    )
    ax.set_ylim(4.4, -0.85)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax = axes[1, 0]
    obs = di["metrics"]
    ax.axvspan(obs["observed_low"], obs["observed_high"], color=green, alpha=0.16)
    ax.axvline(
        di["comparison"]["points"][0]["observed"],
        color=green,
        lw=1.1,
        label="Corrected radio measurement",
    )
    for j, (r, c) in enumerate(
        ((sc, red), (di, blue), (binary.chime_report(), "#44474a"))
    ):
        metrics = r["metrics"]
        x = r["comparison"]["points"][0]["hajduch"]
        ax.plot(
            [metrics["forecast_low"], metrics["forecast_high"]], [j, j], color=c, lw=3
        )
        ax.plot(x, j, "o", color=c, ms=5)
    ax.set(
        yticks=[0, 1, 2],
        yticklabels=[
            "Clock-rate field",
            "Directional / GR",
            "2013 mass, directional / GR",
        ],
        xlabel="Orbital period change (fs/s)",
        title="Two laws on the same radio clock",
        ylim=(2.65, -0.65),
    )
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    ax = axes[1, 1]
    o = ga["comparison"]["points"][0]
    ax.errorbar(
        o["observed"], 0, xerr=o["observed_se"], color=green, fmt="o", capsize=3
    )
    for j, (key, metric, color) in enumerate(
        (
            ("hajduch", ga["metrics"], red),
            ("standard", ga["standard"]["metrics"], blue),
        ),
        1,
    ):
        ax.plot(
            [metric["forecast_low"], metric["forecast_high"]], [j, j], color=color, lw=3
        )
        ax.plot(o[key], j, "o", color=color, ms=5)
    ax.axvline(0, color=".65", lw=0.8)
    ax.set(
        yticks=[0, 1, 2],
        yticklabels=["Gaia DR4 (1 SE)", "Clock-rate field", "Directional / GR"],
        xlabel="Parallax (milliarcseconds)",
        title="Distance check without a cooling track",
        ylim=(2.65, -0.65),
    )
    for ax in axes.ravel():
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
        ax.title.set_fontsize(11)
    fig.savefig(out / "j0348-optical-radio.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/j0348-spectra"))
    draw(parser.parse_args().out)
