"""Plot Q3 on the original time axis from the reproducible residual table."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot(directory):
    records = {"open": [], "passing_16": []}
    with (directory / "waveform_residuals.csv").open() as source:
        for row in csv.DictReader(source):
            if (
                row["site"] == "3"
                and row["observable"] == "population"
                and row["switch"] in records
            ):
                records[row["switch"]].append(
                    tuple(float(row[key]) for key in ("ns", "observed", "finite"))
                )
    fig, axes = plt.subplots(2, 1, figsize=(8, 5.2), layout="constrained")
    for axis, window in zip(axes, (300, 1400)):
        baseline = [r for r in records["open"] if r[0] <= window]
        ts, data, old = zip(*baseline)
        axis.plot(ts, data, ".", ms=3, color="#47525a", label="Published bright marks")
        axis.plot(ts, old, lw=1.45, color="#266581", label="Initially open")
        t, _, p = zip(*(r for r in records["passing_16"] if r[0] <= window))
        axis.plot(t, p, lw=1.45, color="#b25128", label="Passing pulse, 16 links")
        axis.set(xlim=(0, window), ylim=(-0.04, 1.04), ylabel="Q3 population")
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.01))
    axes[-1].set_xlabel("Time from preparation (ns)")
    fig.savefig(directory / "trigger_waveforms.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    plot(parser.parse_args().directory)
