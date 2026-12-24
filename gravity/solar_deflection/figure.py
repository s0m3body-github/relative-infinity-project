"""Plot the eclipse coefficient measurements and the two 2017 reductions."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from . import records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/solar-deflection/eclipse.png"))
    out = parser.parse_args().out
    report = records.limb_report()
    full = report["metrics"]["limb_arcsec"]
    comparison = report["comparison"]
    points = comparison["points"]
    alternatives = comparison["scale_sensitivity"]
    blue, orange, gray = "#185d79", "#a94e12", "#63666a"

    fig, (limb, stars) = plt.subplots(1, 2, figsize=(11.8, 4.7), layout="constrained")
    limb.set_title("Deflection at the solar limb", loc="left")
    limb.axvline(full, color=blue, lw=1.6)
    limb.axvline(full / 2, color=gray, linestyle="--", lw=1.3)
    labels = []
    for y, point in enumerate(sorted(points + alternatives, key=lambda p: p["date"])):
        err = point["observed_se"]
        label = point["setting"].replace(" refraction and aberration scale", ", alternate scale")
        label = label.replace(" astrograph fitted scale", " astrograph, fitted scale")
        labels.append(f"{point['date'][:4]}  {label}")
        if err is None:
            limb.plot(point["observed"], y, marker="D", mfc="white", mec=orange, ms=6)
        else:
            limb.errorbar(point["observed"], y, xerr=err, fmt="o", color=blue, capsize=3)
    limb.set(yticks=range(len(labels)), yticklabels=labels, xlabel="Outward limb coefficient (arcsec)")
    limb.tick_params(axis="y", labelsize=9, length=0)
    limb.invert_yaxis()
    limb.text(0, -0.18, "Bars show one converted error unit. Open diamonds mark\n"
              "scale-dependent reductions with unquantified uncertainty.",
              transform=limb.transAxes, va="top", fontsize=8.5, color=gray)

    stars.set_title("Casper Mountain, 2017", loc="left")
    rho = np.linspace(1.45, 5, 200)
    stars.plot(rho, full / rho, color=blue, label="Smooth Hajduch and GR")
    stars.plot(rho, full / (2 * rho), color=gray, linestyle="--", label="Half bending")
    data = records.star_report()["comparison"]["points"]
    for method, marker, color in [("MaxIm DL", "o", blue), ("Astrometrica", "^", orange)]:
        subset = [p for p in data if p["reduction"] == method]
        stars.scatter([p["impact_solar_radii"] for p in subset], [p["observed"] for p in subset],
                      s=31, marker=marker, facecolors="none", edgecolors=color, label=method, zorder=3)
    stars.set(xlabel="Distance from Sun’s centre (solar radii)", ylabel="Outward stellar shift (arcsec)")
    stars.legend(frameon=False, fontsize=9)
    for ax in (limb, stars):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.15)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
