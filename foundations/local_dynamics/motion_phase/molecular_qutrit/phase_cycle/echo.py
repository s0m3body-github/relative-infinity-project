"""Reimpose each earlier cross-echo profile on the feasible 83-reading problems."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from ..pairing.indistinguishable import freeze_cross_echo
from ..broadening.study import PREPARATIONS, write
from .archive import KEY, OTHER, channels, data_vectors, transport


def solve(job):
    path, settings, corr = job
    keys = channels()
    target = keys.index(KEY)
    ids = np.delete(np.arange(len(keys)), target)
    ys, bs = data_vectors(keys)
    with np.load(path / (settings["schedule"] + ".npz")) as grid:
        k = grid["modes"].tolist().index(settings["mode"])
        z = grid["data"][k, PREPARATIONS.index(settings["prep"])]
    n = z.shape[-1]
    z = z.reshape(len(keys), n * n)
    lp = transport(n, z, keys, corr)
    freeze_cross_echo(lp, corr)
    c = np.r_[z[ids], -z[ids]]
    limit = np.r_[ys[ids] + bs[ids], -ys[ids] + bs[ids]]
    gap = z[target] - z[keys.index(OTHER)]
    bands = np.r_[bs[ids], bs[ids]]
    enlarged = np.c_[c, -bands]
    best = lp.solve(
        np.r_[np.zeros(n * n), 1.0], enlarged, np.r_[ys[ids], -ys[ids]], extra=True
    )
    row = {k: settings[k] for k in ("schedule", "mode", "prep")}
    row.update(correlation=corr, minimum_band=best.fun, gap_min="", gap_max="")
    if best.fun <= 1:
        row.update(
            gap_min=lp.solve(gap, c, limit).fun, gap_max=-lp.solve(-gap, c, limit).fun
        )
    return row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid", type=Path, required=True)
    args = p.parse_args()
    with (args.grid / "archive_bounds.csv").open() as stream:
        jobs = [
            (args.grid, r, corr)
            for r in csv.DictReader(stream)
            if r["gap_min"]
            for corr in (0.0, 0.75)
        ]
    with ProcessPoolExecutor(5) as pool:
        write(args.grid / "echo_bounds.csv", list(pool.map(solve, jobs)))
