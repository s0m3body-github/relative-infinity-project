"""Plot every visit deletion for the fixed 12 km solution 4 example."""

import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from .download import BUILD
from . import tracks as t, tied


def chart():
    with (BUILD / "J1757-visits.csv").open() as f:
        rows = list(csv.DictReader(f))
    source = json.loads((t.HERE / "influence.json").read_text())["linear"]
    assert len(rows) == len(source) == 30
    for r, v in zip(rows, source):
        assert r["visit"].startswith(v["band"]) and int(r["distinct"]) == v["n"]
        assert abs(float(r["first_mjd"]) - v["mjd"]) < 1e-7

    def models(key):
        path = t.BUILD / f"action-{key}-result.json"
        return json.loads(path.read_text())["models"]

    visit, prediction = models("visits"), models("influence")
    ink, sea, amber = "#14334e", "#006e6a", "#b94c19"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "xtick.color": ink,
                         "ytick.color": ink, "axes.labelcolor": ink})
    fig, ax = plt.subplots(figsize=(12, 5.9))
    fig.subplots_adjust(left=.077, right=.985, bottom=.253, top=.765)
    fig.text(.028, .925, "Which observations change the timing comparison most?",
             fontsize=18, weight="bold")
    fig.text(.029, .867, "PSR J1757−1854    /    Polarization solution 4    /    "
             "12 km star    /    One visit omitted at a time", fontsize=11)
    for x, end, label in [(0, 15, "MeerKAT L"), (15, 22, "MeerKAT S1"),
                          (22, 30, "Green Bank L")]:
        ax.axvspan(x-.5, end-.5, color="#e5f4f3" if x == 15 else "#f2f5f8")
        ax.text((x+end-1)/2, 21.52, label, ha="center", weight="bold")
    ax.axhline(tied.LIMIT11, ls="--", color=ink, lw=1.1)
    ax.set_ylim(15.15, 22)
    ax.set_xlim(-.5, 29.5)
    ax.set_yticks(range(16, 22))
    ax.set_ylabel("Excess weighted squared residual")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xticks(np.arange(30), [r["earliest_utc"][:10] for r in rows],
                  fontsize=8.5, rotation=52, ha="right", rotation_mode="anchor")
    ax.tick_params(length=0, pad=5)
    for key, name, color, dx, mark in [
        ("alternate/4", "Alternating", sea, -.1, "o"),
        ("reference/4", "GR advance", amber, .1, "D"),
    ]:
        score = visit[key]["13.85"]["worked"]["scores"]["linear"]
        y = np.array(prediction[key]["13.85"]["linear"]["worked"]["omitted"])
        x = np.arange(len(y)) + dx
        ax.vlines(x, score, y, color=color, lw=1.1)
        ax.scatter(x, y, marker=mark, color=color, s=22, zorder=5,
                   label=f"{name}   ·   all visits {score:.3f}")
        if key == "alternate/4":
            for j in np.argsort(y)[:3]:
                ax.text(j, y[j]-.42, f"{y[j]:.2f}", ha="center", color=color, weight="bold")
    ax.lines[0].set_label(f"Screen {tied.LIMIT11:.3f}")
    fig.legend(loc="upper left", bbox_to_anchor=(.021, .848), ncol=3, frameon=False)
    fig.text(.029, .035, "Lower scores mean closer agreement with a free orbit fit. "
             "Each visit has its own offset and slope. The full analysis keeps all 30 visits.",
             fontsize=10)
    fig.savefig(BUILD / "J1757-influence.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    chart()
