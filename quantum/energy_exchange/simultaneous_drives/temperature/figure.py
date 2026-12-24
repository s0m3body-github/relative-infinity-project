"""Temperature transfer and delay-dependent spin resonance on separate campaigns."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from . import model, records


def draw(out):
    baths, series = records.inputs()
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
    colors = ["#b34426", "#126591", "#258263"]
    for q, ax in zip((1, 2), axes[:2]):
        therm = records.thermometer(baths, q)
        gains = model.gain_for(therm, records.curve(series, q, 50)[0], 2)
        for temp, c in zip((100, 150, 200), colors):
            curve, se0 = records.curve(series, q, temp)
            e, y, se = np.array(curve).T
            uncertainty = np.hypot(se, se0)
            uncertainty[0] = 0.0
            ax.errorbar(e, y, yerr=uncertainty, fmt="o", ms=2.8, lw=0.6, c=c)
            ax.plot(
                e,
                [model.shift(therm, temp, x, gains) for x in e],
                c=c,
                lw=1.5,
                label=f"{temp} mK",
            )
        ax.axhline(0, lw=0.7, c="grey")
        ax.set(
            title=f"Spin Q{q}",
            xlabel="Prepulse energy (equivalent π pulses)",
            ylim=(-210, 890),
        )
    axes[0].set_ylabel("Shift from zero prepulse (kHz)")
    axes[0].legend(frameon=False, fontsize=8)
    ax = axes[2]
    data = [
        (
            float(r["setting"]),
            1000 * (float(r["center_MHz"]) - 15978.0),
            1000 * float(r["conditional_se_MHz"]),
        )
        for r in series
        if r["axis"] == "delay_us"
    ]
    for series_, color, marker, label in [
        (data[::2], "#777", "o", "Calibration"),
        (data[1::2], "#9c312c", "s", "Held out"),
    ]:
        x, y, se = np.array(series_).T
        ax.errorbar(
            x / 1000, y, yerr=se, fmt=marker, color=color, ms=4, lw=0.8, label=label
        )
    fit = model.recovery_fit(data[::2])
    timeline = np.linspace(0, 4000, 150)
    ax.plot(
        timeline / 1000,
        [model.recovery_value(fit, t) for t in timeline],
        c="#333",
        lw=1.3,
        label="One thermal mode",
    )
    xtrain, ytrain, _ = np.array(data[::2]).T
    straight = np.polyfit(xtrain, ytrain, 1)
    ax.plot(
        timeline / 1000,
        np.polyval(straight, timeline),
        ls="--",
        lw=1,
        c="#247781",
        label="Linear trend",
    )
    ax.set(
        title="Recovery at 50 mK",
        xlabel="Time after prepulse (ms)",
        ylabel="Frequency above 15.978 GHz (kHz)",
    )
    ax.legend(frameon=False, fontsize=8)
    for ax in axes:
        ax.grid(axis="y", alpha=0.18)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=records.HERE / "temperature.png")
    draw(parser.parse_args().out)
