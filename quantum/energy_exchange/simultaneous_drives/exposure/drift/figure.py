"""Draw the five plotted spin contrasts and the sensitivity to scan drift."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt

from .records import DATA


def make(out):
    fits = json.loads((DATA / "fits.json").read_text())
    fig, ax = plt.subplots(1, 2, figsize=(9, 4), sharey=True, layout="constrained")
    for a, (title, key, error) in zip(
        ax,
        [
            ("Constant run offsets", "value_kHz", "se_kHz"),
            (
                "Linear drift fitted on other settings",
                "after_linear_drift_kHz",
                "after_linear_drift_se_kHz",
            ),
        ],
    ):
        for line, off, colour, symbol in [
            ("rabi", -0.12, "#006b70", "o"),
            ("gaussian", 0.12, "#845435", "s"),
        ]:
            series = [fits[str(q)][line] for q in range(1, 6)]
            a.errorbar(
                [v[key] for v in series],
                [q + off for q in range(1, 6)],
                xerr=[v[error] for v in series],
                marker=symbol,
                ls="none",
                ms=5,
                capsize=2,
                color=colour,
                label=line.capitalize(),
            )
        a.axvline(0, ls="--", lw=1, color=".45")
        a.set_yticks(range(1, 6), [f"Q{q}" for q in range(1, 6)])
        a.set_ylim(5.5, 0.5)
        a.set_xlim(-310, 165)
        a.set_title(title, fontsize=12)
        a.set_xlabel(
            "Amplitude rise − duration rise (kHz)"
            if key == "value_kHz"
            else "Measured − fitted drift contrast (kHz)"
        )
        a.spines[["top", "right"]].set_visible(False)
    ax[0].legend(frameon=False, fontsize=9)
    fig.savefig(out, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, default=Path(__file__).parent / "matched_spins.png"
    )
    make(p.parse_args().out)
