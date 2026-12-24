"""Plot the measured lensing spectrum and two clock readings allowed by both surveys."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .records import archive

HERE = Path(__file__).parent


def draw(out, forecasts, clocks):
    data = archive(forecasts)
    witnesses = json.loads(clocks.read_text())
    act = data["observations"]["act"]
    controls = np.asarray(data["models"]["high/fixed"]["act"])
    ell = np.asarray(act["ell"])
    fig, (lens, time) = plt.subplots(
        1, 2, figsize=(10.8, 4.0), width_ratios=[1.55, 1], layout="constrained"
    )
    lens.errorbar(
        ell,
        np.asarray(act["observed"]) / controls,
        np.asarray(act["errors"]) / controls,
        fmt="o",
        ms=4,
        color="#202a36",
        capsize=2,
        label="ACT measurements",
        zorder=4,
    )
    lens.axhline(1, color="#737373", lw=1, ls=":", label="Fixed electron, high rate")
    quiet = (
        np.array([data["models"][f"high/1e-{p}-d16"]["act"] for p in (31, 30, 29)])
        / controls
    )
    lens.fill_between(
        ell, quiet.min(axis=0), quiet.max(axis=0), color="#168369", alpha=0.38
    )
    lens.plot(
        ell, quiet[1], color="#116a52", lw=2, label="Low density, all three periods"
    )
    for p, label, style in [
        (31, "1,311 Myr", "--"),
        (30, "131 Myr", "-."),
        (29, "13.1 Myr", "-"),
    ]:
        lens.plot(
            ell,
            np.asarray(data["models"][f"high/1e-{p}-d1"]["act"]) / controls,
            color="#855139",
            ls=style,
            lw=1.5,
            label="Higher density, " + label,
        )
    lens.set(
        xlabel="Angular multipole L",
        ylabel="Lensing power / high-rate fixed-electron prediction",
        title="Microwave lensing",
        ylim=(0.35, 1.18),
        xlim=(32, 740),
    )
    lens.legend(
        fontsize=8,
        frameon=False,
        loc="lower left",
        ncol=2,
        columnspacing=0.8,
        handlelength=1.8,
    )
    pair = witnesses["red-giant electron"]["separated_clocks"]["refined"]["pair"]
    time.axhspan(
        -3.1 - 3.4,
        -3.1 + 3.4,
        color="#b6c8d6",
        alpha=0.5,
        label="Measured drift ± 1 standard error",
    )
    time.axhline(-3.1, color="#506a7a", lw=1.2)
    time.axhline(0, color="#737373", lw=1, ls=":")
    for xpos, p in enumerate(pair):
        y = p["clock_1e17_per_year"]
        time.scatter(xpos, y, s=52, color="#116a52", zorder=4)
        time.annotate(
            f"{y:+.2f}",
            (xpos, y),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            color="#145844",
            weight="bold",
        )
    time.set_xticks([0, 1], [f"{p['inputs']['H0']:.4f}" for p in pair])
    time.set(
        xlim=(-0.48, 1.48),
        ylim=(-10.2, 5.3),
        ylabel="Clock drift (10⁻¹⁷ per year)",
        xlabel="Expansion rate (km/s/Mpc)",
        title="Two survey-compatible clock forecasts",
    )
    time.legend(loc="lower center", frameon=False, fontsize=8)
    for ax in (lens, time):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=".92", lw=0.8)
    fig.savefig(out, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--forecasts", type=Path, default=HERE / "forecasts.json.gz")
    parser.add_argument("--clocks", type=Path, default=HERE / "clock-examples.json")
    args = parser.parse_args()
    draw(args.out, args.forecasts, args.clocks)
