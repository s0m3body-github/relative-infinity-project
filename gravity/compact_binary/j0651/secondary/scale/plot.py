"""Plot the measured phase contrast and the optical constraint on the companion speed."""

import argparse
import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def run(out):
    def read(name):
        return json.loads((out / (name + ".json")).read_text())

    observed = json.loads(
        (Path(__file__).parent / "data/mmt-atmosphere.json").read_text()
    )
    keck = next(r for r in read("keck-pressure") if r["case"] == "nominal")
    surface = next(r for r in read("phase-pressure") if r["case"] == "nominal")
    plt.rcParams.update(
        {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.8, 4.35), layout="constrained")
    left.axhline(0, color="#c4ccd1", linewidth=0.8)
    left.axvline(0, color="#c4ccd1", linewidth=0.8)
    means = np.array(keck["delta_K_dex"])
    angle = np.linspace(0, 2 * np.pi, 200)
    contour = means[:, None] + np.sqrt(2.30) * np.linalg.cholesky(
        keck["paired_covariance_K_dex"]
    ) @ np.array([np.cos(angle), np.sin(angle)])
    left.fill(*contour, color="#c4e1e9", alpha=0.7, label="Keck paired error ellipse")
    left.plot(*means, "o", color="#07657a", label="Keck, two nights")
    for j, (a, b) in enumerate(keck["nights"].values()):
        left.plot(
            b["temperature_K"] - a["temperature_K"],
            b["logg"] - a["logg"],
            marker="o",
            linestyle="none",
            ms=5,
            color="#07657a",
            markerfacecolor="white",
            label="Keck, single night" if j == 0 else None,
        )
    left.scatter(
        observed["quadrature_minus_all_temperature_K"],
        observed["quadrature_minus_all_logg_dex"],
        marker="D",
        s=47,
        color="#b34420",
        label="MMT, published",
    )
    left.scatter(
        surface["apparent_temp_shift_K"],
        surface["apparent_logg_shift"],
        marker="x",
        s=75,
        color="#252433",
        label="MMT shutter model",
    )
    left.set(
        xlabel="Change in fitted temperature (K)",
        ylabel="Change in fitted log surface gravity (dex)",
        xlim=(-760, 850),
        ylim=(-0.25, 0.25),
        title="Fastest exposures minus all exposures",
    )
    left.legend(frameon=False, fontsize=8, loc="upper left", ncol=2)
    rows = read("joint-pressure")
    for shape, source, label, color, style in [
        ("roche", "sloan", "Sloan pressure, Roche brightness", "#07657a", "-"),
        (
            "free_modulation",
            "sloan",
            "Sloan pressure, free brightness",
            "#07657a",
            "--",
        ),
        ("roche", "hermes_keck", "MMT pressure, Keck velocity", "#b34420", "-"),
    ]:
        row = next(r for r in rows if r["shape"] == shape and r["source"] == source)
        points = row["profile"]
        right.plot(
            [p[0] for p in points],
            [p[1] for p in points],
            style,
            color=color,
            linewidth=2,
            label=label,
        )
    right.axhline(1, color="#858585", linewidth=0.75, linestyle=":")
    right.set(
        xlabel="Assumed faint-star speed (km/s)",
        ylabel="Increase in optical χ²",
        xlim=(220, 475),
        ylim=(-0.1, 7.3),
        title="Speed inferred without orbital decay",
    )
    right.legend(frameon=False, fontsize=8, loc="upper left")
    fig.savefig(out / "pressure-and-velocity.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    run(p.parse_args().out)
