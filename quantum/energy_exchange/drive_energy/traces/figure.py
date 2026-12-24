"""Draw held-out diagnostics and the independent Cottet preparation transfer."""

import csv

import matplotlib.pyplot as plt

from .analyse import HERE


def dataset(filename):
    with (HERE / filename).open() as f:
        return list(csv.DictReader(f))


def main():
    records = [r for r in dataset("predictions.csv") if r["split"] == "holdout"]
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3), layout="constrained")
    for ax, angle, key, title in zip(
        axes,
        (2.6, 1.8),
        ("all", "e_minus_g"),
        ("All runs at 2.6π", "Excited minus ground at 1.8π"),
        strict=True,
    ):
        part = [
            r
            for r in records
            if float(r["angle_pi"]) == angle and r["observable"] == key
        ]
        x = [float(r["time_ns"]) for r in part]
        ax.plot(
            x,
            [float(r["finite_nominal"]) for r in part],
            color="#176a62",
            label="Main-text rule",
        )
        if key != "all":
            ax.plot(
                x,
                [float(r["finite_acceptance"]) for r in part],
                color="#a65122",
                ls="--",
                label="Acceptance rule",
            )
        ax.scatter(
            x,
            [float(r["observed"]) for r in part],
            s=14,
            edgecolor="#243442",
            facecolor="white",
            label="Measured",
            zorder=3,
        )
        ax.set(
            xlabel="Displayed time (ns)",
            ylabel="Photons/ns",
            title=title,
            xlim=(0, 400),
        )
        ax.axvspan(0, 50, color="#848484", alpha=0.09)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(HERE / "heldout.svg")
    plt.close(fig)

    data = dataset("cottet_measurements.csv")
    check = dataset("cottet_transfer.csv")
    fig, ax = plt.subplots(figsize=(7.3, 2.55), layout="constrained")
    for symbol, key, label, color in (
        ("v", "cold", "0.17 K endpoint", "#587b96"),
        ("^", "hot", ">8 K endpoint", "#b38363"),
        ("o", "middle", "0.40 K held out", "#233641"),
    ):
        ax.errorbar(
            range(len(data)),
            [float(r[key]) for r in data],
            yerr=[float(r[key + "_bar"]) for r in data],
            fmt=symbol,
            ms=4,
            lw=0.8,
            color=color,
            markerfacecolor="white",
            label=label,
        )
    ax.plot(
        range(len(check)),
        [float(r["predicted"]) for r in check],
        color="#137167",
        label="Mixture prediction",
    )
    ax.set(
        xlabel="Successive measured times",
        ylabel="Excess photons/µs",
        xticks=[0, 3, 6, 9, 13],
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, ncols=2)
    fig.savefig(HERE / "cottet.svg")
    plt.close(fig)


if __name__ == "__main__":
    main()
