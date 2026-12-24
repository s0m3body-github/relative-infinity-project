"""Remove the integral and both normalized thresholds. Keep only P20/P70."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import echo_bounds as eb
from .data import save, sha
from .g_return import jsonable

PANELS = ((15, 8, 66, 19, 22, 25), eb.ROWS[:28])


class Contrast(eb.Test):
    def __init__(self, p, i):
        super().__init__(p)
        self.rows = PANELS[i]
        ids = [eb.ROWS.index(k) for k in self.rows]
        u, v = [eb.ROWS.index(k) for k in (96, 99)]
        lower = np.r_[self.low[ids], self.low[u] / self.high[v]]
        self.high = np.r_[self.high[ids], self.high[u] / self.low[v]]
        self.low = lower
        # 1 is the direct 2p yield, before division by the common integral.
        self.ix = (
            [self.ix[0][j] for j in ids + [u, v]],
            [self.ix[1][j] for j in ids] + [1, 1],
        )

    def enclose(self, boxes, spin, mode):
        a, b = super().enclose(boxes, spin, mode)

        def divide(x, y, fallback):
            return np.column_stack(
                (
                    x[:, :-2],
                    np.divide(
                        x[:, -2],
                        y[:, -1],
                        out=np.full(len(x), fallback),
                        where=y[:, -1] > 0,
                    ),
                )
            )

        return divide(a, b, 0.0), divide(b, a, np.inf)


def run(i):
    p = eb.det.profile(eb.es.SHAPES[i])
    checks = [Contrast(p, k) for k in range(len(PANELS))]
    results = []
    for mode in (-1, 1, 0):
        for spin in range(3):
            for t in checks:
                x = t.check(spin, mode)
                if x["remaining"] == 0:
                    break
            results.append(
                {
                    "size": len(t.rows) + 1,
                    "unresolved": x["remaining"],
                    "cells": x["cells"],
                    "gap": x["clearance"],
                }
            )
    return jsonable(results)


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
