"""Compute complete open collision columns on the spectroscopically seeded hydrogen target."""

from simulator.job_budget import solver_workers

if __name__ == "__main__":
    from simulator.job_budget import enter
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from multiprocessing import get_context
from pathlib import Path

from ... import generate
from ..material_channels import capture
from . import atom


def configuration(states, radius, directory):
    cfg = capture.configuration(36 if states == 36 else 34, directory, 1)
    if states in (6, 7, 8):
        cfg.counts = (3, states - 4, 1)
    elif states == 12:
        cfg.counts = (5, 4, 3)
        cfg.scalar_response = True
    elif states not in (34, 36):
        raise ValueError(
            "The supported hydrogen target sizes are 6, 7, 8, 12, 34 and 36"
        )
    cfg.bound_shell = 3
    cfg.bound_radius = radius
    return cfg


def run(states, radius, energies, directory, workers, first, last):
    if workers < 1 or not 0 <= first <= last <= 112:
        raise ValueError(
            "Use a positive worker count and an angular range from 0 to 112"
        )
    workers = solver_workers(workers)
    folder = directory / f"n{states}-r{radius}"
    folder.mkdir(parents=True, exist_ok=True)
    cfg = configuration(states, radius, folder)
    jobs = [
        (states, energy, j, folder)
        for energy in energies
        for j in range(first, last + 1)
        if not (folder / f"{energy}-{j}.json").exists()
    ]
    generate.initialize(cfg)
    print(
        f"{folder} energies {energies}, {len(jobs)} sectors, {workers} workers",
        flush=True,
    )
    collect = partial(capture.sector, compare_old=False)
    if workers == 1:
        for job in jobs:
            collect(job)
        return
    with ProcessPoolExecutor(
        max_workers=workers, mp_context=get_context("fork")
    ) as pool:
        for done, _ in enumerate(pool.map(collect, jobs, chunksize=1), 1):
            if done % 16 == 0 or done == len(jobs):
                print(f"{done}/{len(jobs)}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("states", type=int, choices=(6, 7, 8, 12, 34, 36))
    p.add_argument("energies", type=float, nargs="+")
    p.add_argument("--radius", type=int, default=atom.support(1e-4))
    p.add_argument(
        "--directory", type=Path, default=Path("build/hydrogen-spectral-target")
    )
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--last", type=int, default=112)
    a = p.parse_args()
    run(a.states, a.radius, a.energies, a.directory, a.workers, a.first, a.last)
