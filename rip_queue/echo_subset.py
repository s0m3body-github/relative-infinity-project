"""Find small sets of readings sufficient to exclude a common storage path."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from . import echo_bounds as eb
from .data import save, sha
from .g_return import jsonable

ORDER = (15, 8, 66, 96, 99, 19, 22, 25, 48, 54, 65, 67)
SIZES = (4, 5, 8, 12)


def panel(p, size):
    ids = [eb.ROWS.index(i) for i in ORDER[:size]]
    t = eb.Test(p)
    t.low = t.low[ids]
    t.high = t.high[ids]
    t.ix = tuple([x[i] for i in ids] for x in t.ix)
    return t


def run(i):
    p = eb.det.profile(eb.es.SHAPES[i])
    checks = [panel(p, size) for size in SIZES]
    result = []
    for mode in (-1, 1, 0):
        for spin in range(3):
            for size, t in zip(SIZES, checks, strict=True):
                x = t.check(spin, mode)
                if x["remaining"] == 0:
                    break
            result.append(
                {
                    "size": size,
                    "unresolved": x["remaining"],
                    "cells": x["cells"],
                    "gap": x["clearance"],
                }
            )
    return jsonable(result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    p.add_argument("--extra", type=Path)
    args = p.parse_args()
    inputs = eb.trials.stamp(args.folder, args.extra)
    for name in (__file__, eb.__file__):
        inputs[Path(name).name] = sha(name)
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=eb.init,
        initargs=(args.folder, args.extra, args.n),
    ) as pool:
        records = list(pool.map(run, range(len(eb.es.SHAPES))))
    save(args.out, {"inputs": inputs, "n": args.n, "records": records})
