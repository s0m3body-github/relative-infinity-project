"""Measured thermal profiles and population forecasts on the same display scales."""

import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from ..records import STATES, calibrated
from ..uncertainty import native_population
from . import thermal, forecast, line


def draw(out):
    fits = thermal.calibration()
    obs = thermal.profiles()
    fig, axes = plt.subplots(
        1,
        3,
        figsize=(12, 3.8),
        layout="constrained",
        gridspec_kw={"width_ratios": [1, 1, 1.5]},
    )
    for i, ax in enumerate(axes[:2]):
        data = thermal.Echo(obs[i])
        mask = abs(data.t) < 2.3
        ax.scatter(data.t[mask], data.y[mask], s=7, color="#212d36", label="Measured")
        for model, color, desc in (
            ("shared", "#14776a", "Hyperfine spread"),
            ("field", "#ae5415", "Field spread"),
        ):
            ax.plot(
                data.t[mask],
                data.signal(*fits[model][0][i])[mask],
                color=color,
                label=desc,
            )
        ax.set(
            title=f"Thermal echo {i}–{i+1}",
            xlabel="Time from echo centre (μs)",
            ylim=(-0.04, 1.26),
        )
    axes[0].set_ylabel("Normalized echo magnitude")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left", handlelength=1.1)
    ax = axes[2]
    x = np.arange(5)
    rows = calibrated()
    data = [native_population(rows, s) for s in STATES]
    ax.errorbar(
        x,
        [float(a - b) for a, b, e in data],
        yerr=[float(e) for a, b, e in data],
        fmt="o",
        capsize=3,
        color="#263442",
        label="Measured, repeat allowance",
    )
    for model, r, offset, color, desc in (
        ("shared", 1, -0.12, "#14776a", "Shared hyperfine"),
        ("free", 0, 0.12, "#9f4f12", "Independent shifts"),
    ):
        p = fits[model][0]
        pred = forecast.predict(
            p[:, 0], thermal.scan_centers()[:, 0], r, "line", p[:, 1]
        )
        ax.scatter(
            x + offset,
            pred["A"][0] - pred["B"][0],
            color=color,
            marker="D",
            s=27,
            label=desc,
        )
    selected = line.carrier_case("profile-measured")
    ax.scatter(
        x + 0.21,
        np.subtract(selected["A"], selected["B"]),
        marker="x",
        color="#6556a0",
        s=35,
        label="Selected by plain controls",
    )
    ax.axhline(0, color="0.75", lw=0.8, zorder=-2)
    ax.set(
        title="Reserved route difference",
        xlabel="Input preparation",
        ylabel="A minus B",
        xticks=x,
        xticklabels=["0", "1", "2", "0 − i1", "1 − i2"],
        ylim=(-0.49, 0.62),
    )
    ax.legend(frameon=False, fontsize=8, ncol=1)
    fig.savefig(out, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=Path(__file__).with_name("thermal_routes.png")
    )
    draw(parser.parse_args().out)
