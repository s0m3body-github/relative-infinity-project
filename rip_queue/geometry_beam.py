"""Fresh packet-resolved energies around the third half-wave of the short path."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from . import approach
from quantum.electron_current.collision_light.response.material_channels import capture

ENERGIES = (
    54.3944,
    54.3943,
    54.3945,
    54.394,
    54.395,
    54.396,
    54.392,
    54.398,
    54.402,
    54.404,
    54.406,
    54.408,
)


def jobs(n):
    if n not in (34, 36):
        raise ValueError(n)
    return [(n, e, j) for e in ENERGIES for j in (*range(1, 17), 0, *range(17, 113))]


def solve(task):
    folder, n, e, j = task
    if 1 <= j <= 16:
        return approach.compute((folder, n, e, j))
    dest = folder / f"n{n}-r40"
    path = dest / f"{e}-{j}.json"
    if not path.exists():
        approach.generate.initialize(approach.solve.configuration(n, 40, dest))
        capture.sector((n, e, j, dest), compare_old=False)
    t = json.loads(path.read_bytes())
    if (t["energy"], t["J"]) != (e, j) or not 0 <= t["defect"] <= 2e-6 or not t["open"]:
        raise ValueError(f"Bad sector {path}")
    return path.name


def run(folder, n, workers):
    (folder / f"n{n}-r40").mkdir(exist_ok=True, parents=True)
    tasks = jobs(n)
    with ProcessPoolExecutor(max_workers=solver_workers(workers)) as pool:
        for i, k in enumerate(pool.map(solve, ((folder, *t) for t in tasks)), 1):
            print(i, len(tasks), k, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    run(**vars(p.parse_args()))
