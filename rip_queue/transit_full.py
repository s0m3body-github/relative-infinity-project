"""Recompute all 113 hydrogen partial waves on each enlarged p space."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from . import transit_basis as tb
from . import geometry_beam as gb
from .data import save, sha


def cases():
    return [
        (n, k, e)
        for e in (54.4, 54.3943, 54.3944)
        for k in ("p1", "p2")
        for n in (36, 34)
    ]


def packet(j):
    return 1 <= j <= 16


def waves(n, k, e):
    if (n, k, e) not in cases():
        raise ValueError((n, k, e))
    return [13, *[j for j in range(1, 17) if j != 13], 0, *range(17, 113)]


def path(folder, n, k, e, j):
    if packet(j):
        return tb.path(folder, n, k, e, j)
    return folder / f"{n}-{k}" / f"{e}-{j}.json"


def solve(args):
    folder, n, k, e, j = args
    dest = path(*args)
    if packet(j):
        return tb.compute(args)
    if not dest.exists():
        cfg = tb.config(n, k)
        gb.approach.generate.initialize(cfg)
        gb.capture.sector((n, e, j, dest.parent), compare_old=False)
    t = json.loads(dest.read_bytes())
    if (t["energy"], t["J"]) != (e, j) or not 0 <= t["defect"] <= 2e-6 or not t["open"]:
        raise ValueError("Invalid high wave")
    norm = np.sum(
        abs(np.array([[complex(*r[s]) for r in t["open"]] for s in (2, 3)])) ** 2,
        axis=1,
    )
    if not np.max(abs(norm - 1)) < 2e-6:
        raise ValueError("Unbalanced open exits")
    return dest.name


def run(folder, workers):
    folder.mkdir(exist_ok=True, parents=True)
    jobs = []
    for n, k, e in cases():
        (folder / f"{n}-{k}").mkdir(exist_ok=True)
        jobs.extend((folder, n, k, e, j) for j in waves(n, k, e))
    stamp = {
        Path(p).name: sha(p)
        for p in (
            __file__,
            tb.__file__,
            gb.capture.__file__,
            tb.approach.__file__,
            tb.approach.scattering.__file__,
            tb.approach.generate.__file__,
        )
    }
    tag = folder / "inputs.json"
    if tag.exists() and json.loads(tag.read_bytes()) != stamp:
        raise ValueError("Different calculation")
    save(tag, stamp)
    with ProcessPoolExecutor(solver_workers(workers)) as pool:
        for i, k in enumerate(pool.map(solve, jobs), 1):
            print(i, len(jobs), k, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("workers", type=int)
    run(**vars(p.parse_args()))
