"""Published doubled-duration readings and forecasts fixed at earlier times."""

import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from .analysis import records, switched_drive
from .early import estimate
from .shots import archive, forecasts


def draw(path):
    fig, axes = plt.subplots(1, 3, figsize=(11.8, 4.2), sharey=True)
    t, b = archive()
    early = estimate(t, b, "interpolated")[1]
    raw = forecasts(t, b)
    keep = [j for j, r in enumerate(early) if r["interpolated"] is not None]
    x = [early[j]["target_us"] for j in keep]
    ax = axes[0]
    ax.plot(
        x,
        [raw[j]["interpolated"] for j in keep],
        "--",
        color="#78818c",
        label="Unit readout",
    )
    ax.plot(
        x,
        [early[j]["interpolated"] for j in keep],
        "o-",
        ms=3,
        color="#186754",
        label="Early calibration",
    )
    ax.axhline(0.5, ls=":", color=".45", label="Constant 0.5")
    y = [early[j]["measured"] for j in keep]
    obs = []
    for i in range(26):
        sub = np.delete(b, i, axis=1)
        loaded = sub[:, :, :, 0]
        loss = ((loaded & ~sub[:, :, :, 1]).sum(1) / loaded.sum(1)).mean(1)
        obs.append([loss[np.argmin(abs(t - v))] for v in x])
    obs = np.array(obs)
    err = np.sqrt(25 / 26 * ((obs - obs.mean(0)) ** 2).sum(0))
    ax.errorbar(x, y, yerr=err, fmt=".", color="black", label="Measured", capsize=2)
    ax.set_title("23 traps, late camera readings")
    ax.set_ylabel("Fraction detected as lost")
    data = records("li")
    both = switched_drive(data, "all")
    for ax, label in zip(axes[1:], ("drive5", "drive6")):
        rs = [r for r in both if r["setting"] == label]
        times = sorted(
            t
            for t in data[label]
            if any(abs(float(t) - r["double_us"]) < 1e-8 for r in rs)
        )
        x = [r["double_us"] for r in rs]
        y = [r["observed"] for r in rs]
        err = [
            np.linalg.norm([float(v[1]) for v in data[label][t].values()]) / 2
            for t in times
        ]
        ax.plot(
            x,
            [r["other_run"] for r in rs],
            "o-",
            ms=3,
            color="#186754",
            label="Other run calibration",
        )
        ax.axhline(
            rs[0]["source_offset"] + rs[0]["active_site_gain"] / 4,
            color=".45",
            ls=":",
            label="Random phase",
        )
        ax.errorbar(x, y, yerr=err, fmt=".", color="black", label="Measured", capsize=2)
        ax.set_title("Two traps, drive atom " + label[-1])
    for ax in axes:
        ax.set_xlabel("Target pulse duration (µs)")
        ax.set_ylim(-0.03, 1.03)
        ax.legend(loc="upper right", fontsize=8, frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, default=Path("build/pulse-doubling/forecasts.png")
    )
    draw(p.parse_args().out)
