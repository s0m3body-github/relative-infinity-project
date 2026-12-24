"""Generate the signed-spin and equal-mixture comparison from the measured table."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from . import model, study


def draw(path):
    data = model.measured()
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 3.8),
                               gridspec_kw={"width_ratios": [1, 2.15]}, layout="constrained")
    for x, y, marker, colour, desc in [
        ([-1, 1], [float(v[1]) for v in study.orientation(data)], "o", "#163d63", "Reserved spin probes"),
        ([-1, 1], [float(v[2]) for v in study.orientation(data)], "x", "#c45c19", "Six-probe prediction"),
    ]:
        a.scatter(x, y, marker=marker, s=90, color=colour, label=desc, zorder=3)
    a.axhline(0, color="0.76", lw=1)
    a.set(xlim=(-1.5, 1.5), ylim=(-1.14, 1.14), ylabel="Signed spin reading",
          xticks=[-1, 1], xticklabels=["Prepared −1", "Prepared +1"],
          yticks=[-1, -.5, 0, .5, 1], title="Opposite orientations")
    a.legend(loc="center", frameon=False, fontsize=9)
    rows = list(study.mixtures(data))
    grid = [[float(v) for n, p, v, _ in rows if n == route]
            for route, weights in model.route_weights()]
    im = b.imshow(grid, cmap="RdBu_r", norm=TwoSlopeNorm(0, -.24, .24), aspect="auto")
    b.set(xticks=range(13), xticklabels=model.LABELS, yticks=range(4),
          yticklabels=["Y1 pair − Z2,Z3", "Y2 pair − Z1,Z3", "Y3 pair − Z1,Z2", "Four H − three Z"],
          title="Different routes to the same nominal state", xlabel="Common probe")
    b.tick_params(axis="x", labelsize=8, rotation=45)
    fig.colorbar(im, ax=b, location="bottom", shrink=.75, pad=.04,
                 label="Difference in projection probability", ticks=[-.2, -.1, 0, .1, .2])
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=model.HERE/"orientation.png")
    draw(parser.parse_args().out)
