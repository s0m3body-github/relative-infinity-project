"""Show the measured swap shape, its residuals, and the independent phase-transfer test."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def draw(out):
    def read(filename):
        return np.genfromtxt(
            out / filename, delimiter=",", names=True, dtype=None, encoding="utf8"
        )

    plt.rcParams.update({"svg.hashsalt": "RIP-local-phase-current", "font.size": 9})
    fig, ((s, e), (r, f)) = plt.subplots(2, 2, figsize=(8.2, 5.6), layout="constrained")
    d = read("swap_waveforms.csv")
    d = d[d["split"] == "interleaved"]
    test = d[d["partition"] == "test"]
    cols = ["#1e706c", "#bf672d"]
    s.plot(d["ns"], d["uniform"], color=cols[0], label="Uniform phase")
    s.plot(d["ns"], d["sharing_cost"], "--", color=cols[1], label="Equal sharing cost")
    s.scatter(
        test["ns"], test["last_1000"], s=10, color="#253044", label="Held-out counts"
    )
    s.set(
        xlabel="Programmed swap duration (ns)",
        ylabel="Classified excited fraction",
        title="Resonant exchange",
    )
    s.legend(frameon=False, fontsize=7, ncol=2, loc="upper right")
    for i, k in enumerate(["uniform", "sharing_cost"]):
        e.scatter(
            test["ns"],
            test["last_1000"] - test[k],
            color=cols[i],
            marker=["o", "x"][i],
            s=14,
        )
    e.axhline(0, color="#97aaa9", lw=0.8)
    e.set(
        xlabel="Programmed swap duration (ns)",
        ylabel="Measured minus predicted fraction",
        title="Held-out residuals",
    )
    rr = read("ramsey_predictions.csv")
    trace = rr[rr["detuning_MHz"] == 28.4]
    r.plot(
        trace["delay_ns"],
        trace["displaced_readout"],
        color="#333a50",
        lw=0.9,
        label="Published trace",
    )
    r.plot(trace["delay_ns"], trace["phase"], color=cols[0], label="Nominal detuning")
    r.plot(
        trace["delay_ns"], trace["erased"], "--", color=cols[1], label="Phase erased"
    )
    r.axvline(60, color="#97aaa9", lw=1)
    r.set(
        xlabel="Receiver delay (ns)",
        ylabel="Displayed receiver signal",
        title="Transferred phase at 28.4 MHz",
    )
    r.legend(frameon=False, fontsize=7)
    fr = read("frequency_test.csv")
    f.axhline(0, color=cols[0], label="Unit-slope prediction")
    f.scatter(
        fr["detuning_MHz"],
        fr["observed_MHz"] - fr["detuning_MHz"],
        s=17,
        color="#333a50",
    )
    f.set(
        xlabel="Applied detuning (MHz)",
        ylabel="Fringe frequency − detuning (MHz)",
        title="All 14 measured fringe frequencies",
    )
    for ax in [s, e, r, f]:
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(out / "phase_current.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "results")
    draw(parser.parse_args().out)
