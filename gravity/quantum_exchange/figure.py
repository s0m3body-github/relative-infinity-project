"""Make the publication plot from the same measurements and predictions as the tests."""

from pathlib import Path

import matplotlib.pyplot as plt

from simulator.evidence import neutron_spectrum


def main():
    labels, finite, standard = [], [], []
    for year in ("2012", "2018", "2021"):
        for p in neutron_spectrum(year)["comparison"]["points"]:
            labels.append(year + "   " + p["setting"])
            finite.append(p["hajduch_minus_observed"] / p["observed_se"])
            standard.append(p["standard_minus_observed"] / p["observed_se"])
    fig, ax = plt.subplots(figsize=(7.0, 3.05), layout="constrained")
    ax.axvspan(-2, 2, color="#e8efed")
    ax.axvline(0, color="#78928f", lw=0.8)
    y = range(len(labels))
    ax.scatter(finite, [n - 0.11 for n in y], s=26, color="#126560", label="Finite")
    ax.scatter(
        standard,
        [n + 0.11 for n in y],
        s=27,
        marker="x",
        color="#953d21",
        label="Continuum",
    )
    ax.set_yticks(list(y), labels)
    ax.invert_yaxis()
    ax.set_xlim(-4.55, 2.45)
    ax.set_xlabel("Predicted minus measured frequency / quoted uncertainty")
    ax.legend(loc="lower right", frameon=True, fontsize=8)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.savefig(
        Path(__file__).with_name("frequency_residuals.svg"), metadata={"Date": None}
    )


if __name__ == "__main__":
    main()
