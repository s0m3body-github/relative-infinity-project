"""Generate half-step strengths for 54.4 eV and three different reference beams."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import pattern_mixture as pm
from . import pattern_spin as ps
from . import pattern_transfer as pt
from .data import sha

MID = (ps.GRID[:-1] + ps.GRID[1:]) / 2


def init(folder, extra, n):
    global beam
    beam = pm.Counts(folder, extra, n)
    pt.init(folder, extra, n)


def run(i):
    law = ps.sw.LAWS[i]
    counts = beam.batch(law, MID)
    y = np.concatenate([m.batch(law, MID) for m in pt.models], axis=-1)
    return np.concatenate(
        [counts, np.stack([y, np.broadcast_to(pm.WEIGHT[:, None], y.shape)], axis=-1)],
        axis=2,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    args = p.parse_args()
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.n),
    ) as pool:
        result = list(pool.map(run, ps.SHARED))
    np.savez_compressed(
        args.out,
        values=np.array(result),
        ids=ps.SHARED,
        grid=MID,
        n=args.n,
        source=sha(__file__),
    )
