"""Measured reversal, and a cross-spin forecast of the phase that survives reversal."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import phase, records


def main():
    report = records.report()
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.35), constrained_layout=True)
    colors = {"Q3": "#205b84", "Q4": "#be582f"}
    left, right = axes
    for q, sc in phase.read_scans().items():
        tr, te = phase.partition(sc)
        fit = phase.calibrate(tr)
        amp = max(te)
        rows = phase.forecasts(q, {amp: te[amp]}, fit)
        for side in (-1, 1):
            xs = [side * r["detuning_MHz"] for r in rows]
            left.plot(
                xs,
                [(r["even"] + side * r["odd"]) * 1000 for r in rows],
                color=colors[q],
                lw=1.5,
            )
            left.scatter(
                xs,
                [(r["observed_even"] + side * r["observed_odd"]) * 1000 for r in rows],
                color=colors[q],
                s=24,
                label=f"{q}, A = {amp:.3f}" if side == 1 else None,
            )
    left.axhline(0, color=".65", lw=0.8)
    left.set(
        title="Phase on opposite sides of resonance",
        xlabel="Second-tone detuning (MHz)",
        ylabel="Spectator phase (mrad)",
    )
    left.legend(frameon=False, fontsize=9)
    values = report["Q3_to_Q4_even_phase"]
    for name, color, label, dash in [
        ("Q3_power_scaled", "#205b84", "Q3 coefficient transferred", "--"),
        ("Q4_local", "#be582f", "Calibrated on Q4", "-"),
    ]:
        r = values[name]["heldout_sweeps"]
        x = [v["amplitude"] for v in r]
        right.plot(
            x,
            [1000 * v["predicted_rad"] for v in r],
            dash,
            color=color,
            lw=2,
            label=label,
        )
    right.scatter(
        x,
        [1000 * v["observed_rad"] for v in r],
        color="#251d22",
        s=30,
        zorder=3,
        label="Q4 measured",
    )
    right.axhline(0, color=".65", lw=0.8)
    right.set(
        title="Phase that survives reversal on Q4",
        xlabel="Second-tone drive amplitude (device units)",
        ylabel="Mean even phase (mrad)",
    )
    right.legend(frameon=False, fontsize=9)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.15)
    fig.savefig(phase.HERE / "detuning.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
