"""Plot the measured spectral gravity and the conditional secondary-velocity windows."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from . import clocks


def main():
    g = clocks.gravity()
    old = clocks.hot.gravity_report()
    v = clocks.secondary_velocity_test()
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 3.9), layout="constrained")
    for ax in (a, b):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", lw=.65, alpha=.24)
        ax.set_axisbelow(True)
        ax.set_ylim(-.9, 2.8)
    colors = ["#9a5524", "#196c70", "#334155"]
    a.set_title("J1539  ·  Surface gravity", loc="left")
    a.axvspan(7.63, 7.87, color="#e2ece4")
    models = [(old["metrics"], old["comparison"]["points"][0]["hajduch"]),
              (g["metrics"], g["comparison"]["points"][0]["hajduch"]),
              (g["standard"]["metrics"], g["comparison"]["points"][0]["standard"])]
    for y, (bounds, center), color in zip((2, 1, 0), models, colors, strict=True):
        a.plot([bounds["forecast_low"], bounds["forecast_high"]], [y, y], color=color, lw=2)
        a.plot(center, y, "o", ms=6, color=color)
    a.plot(g["central_all_returns_log_g"], [1, 1], color=colors[1], lw=7, solid_capstyle="butt")
    a.set_yticks([2, 1, 0], ["Old half share", "Mass-ratio share", "Prompt GR"])
    a.set_xlabel(r"$\log_{10}\,g$  (cgs)")
    a.legend(handles=[Patch(color="#e2ece4", label="Spectrum, two quoted errors"),
                      Line2D([], [], lw=5, color=colors[1], label="All returns at central shape")],
             loc="upper left", bbox_to_anchor=(0, -.19), frameon=False, fontsize=9)
    b.set_title("J0651  ·  Secondary velocity required by timing", loc="left")
    for y, law, color in zip((2, 1, 0), ("quarter", "candidate", "reference"), colors, strict=True):
        lo, hi = v["velocity_windows_kms"][law]
        b.plot([lo, hi], [y, y], color=color, lw=5, solid_capstyle="butt")
        b.text((hi+lo)/2, y+.22, f"{lo:.1f}–{hi:.1f}", ha="center", color=color, fontsize=9)
    b.set_xlim(300, 400)
    b.set_yticks([2, 1, 0], ["Fixed quarter", "Mass-ratio share", "Prompt GR"])
    b.set_xlabel("Secondary centre-of-mass velocity (km/s)")
    b.text(0, -.23, "Central eclipse geometry, primary at 616.9 km/s,\nspin from zero to synchronous.",
           transform=b.transAxes, ha="left", va="top", fontsize=9)
    fig.savefig(Path(__file__).with_name("eclipse-clocks.png"), dpi=160, bbox_inches="tight")


if __name__ == "__main__":
    main()
