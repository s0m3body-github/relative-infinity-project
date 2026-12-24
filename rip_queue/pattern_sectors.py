"""Generate independent off-energy and angular-extension controls for pair packets."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

from . import approach


def tasks(group, shard):
    if shard not in (0, 1):
        raise ValueError("Invalid host")
    if group in ("spread", "wings"):
        waves = range(3, 13) if group == "spread" else (1, 2, 13, 14, 15, 16)
        offsets = (25, -25, 10, -10, 50, -50, 100, -100, 200, -200)
        return [
            ((34, 36)[shard], (54400 + d) / 1000, j) for d, j in product(offsets, waves)
        ]
    if group != "extend":
        raise ValueError(group)
    pairs = list(
        dict.fromkeys(
            (n, e)
            for g in ("main", "small", "spin")
            for n, e, _ in approach.tasks(g, 0)
        )
    )
    return [(n, e, j) for n, e in pairs for j in ((1, 13, 15), (2, 14, 16))[shard]]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("group", choices=("spread", "wings", "extend"))
    p.add_argument("shard", type=int)
    p.add_argument("workers", type=int)
    args = p.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    jobs = [(args.folder, *item) for item in tasks(args.group, args.shard)]
    with ProcessPoolExecutor(max_workers=solver_workers(args.workers)) as pool:
        for i, s in enumerate(pool.map(approach.compute, jobs), 1):
            print(f"{i}/{len(jobs)} {s}", flush=True)
