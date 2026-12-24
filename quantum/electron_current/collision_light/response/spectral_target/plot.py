"""Draw the signed residual for each measured orbital and angle."""

import argparse
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .. import mixture
from ..material_channels import measurements as original
from . import measurements as m


def draw(path):
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.1), layout="constrained")
    for e, ax in zip((54.4, 19.6), axes, strict=True):
        report = m.panel(e, False)
        obs = m.rows(e, False)
        pts = report["comparison"]["points"]
        x = list(range(len(obs)))
        ax.axhspan(-2, 2, color="#e9f1f0", zorder=0)
        ax.axhline(0, color="#7e8d92", linewidth=0.65)
        for y in (-2, 2):
            ax.axhline(y, color="#758c88", linestyle=":", linewidth=0.8)
        side = (
            [
                p["signed_hajduch_bars"]
                for p in original.report("raw")["comparison"]["points"]
            ]
            if e == 54.4
            else [mixture.signed_error(r["wang"], r) for r in obs]
        )
        ax.scatter(
            [i - 0.21 for i in x],
            side,
            s=29,
            facecolors="white",
            edgecolors="#476245",
            marker="s",
            label="Earlier finite atom" if e == 54.4 else "Wang et al.",
            zorder=3,
        )
        ax.scatter(
            x,
            [p["signed_standard_bars"] for p in pts],
            s=32,
            color="#aa571f",
            marker="^",
            label="PECS",
            zorder=3,
        )
        ax.scatter(
            [i + 0.21 for i in x],
            [p["signed_hajduch_bars"] for p in pts],
            s=26,
            color="#104d74",
            marker="o",
            label="Revised finite atom",
            zorder=4,
        )
        boundary = [i for i in x[1:] if obs[i]["orbital"] != obs[i - 1]["orbital"]]
        for i in boundary:
            ax.axvline(i - 0.5, color="#c6ced1", lw=0.8)
        for left, right in zip([0] + boundary, boundary + [len(obs)], strict=True):
            ax.text(
                (left + right - 1) / 2,
                0.96,
                obs[left]["orbital"],
                transform=ax.get_xaxis_transform(),
                va="top",
                ha="center",
                fontsize=10,
                color="#263c45",
            )
        ax.set_xticks(x, [str(r["angle_deg"]) for r in obs], fontsize=9)
        ax.set_xlim(-0.65, len(obs) - 0.35)
        ax.set_ylim((-2.8, 3.8) if e == 54.4 else (-6.85, 4.0))
        ax.set_title(f"{e:g} eV", loc="left", weight="bold", fontsize=12)
        ax.set_ylabel("Signed statistical bars", fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(
            loc="lower center",
            bbox_to_anchor=(0.62, 0.985),
            ncol=3,
            frameon=False,
            fontsize=9,
        )
    axes[-1].set_xlabel(
        "Electron scattering angle (degrees), grouped by the final hydrogen orbital"
    )
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=m.HERE / "angular-residuals.png")
    p.add_argument("--data", type=Path, default=m.DATA)
    a = p.parse_args()
    m.DATA = a.data
    draw(a.out)
