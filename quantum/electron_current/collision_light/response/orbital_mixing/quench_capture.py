"""Solve the additional nominal 55 eV energy visible in Kauppila, Ott and Fite, Fig. 6."""

from simulator.job_budget import solver_workers

if __name__ == "__main__":
    from simulator.job_budget import enter
    enter(exclusive=True)


import argparse
from functools import partial
import gzip
import json
from multiprocessing import get_context
from pathlib import Path
from ... import generate
from ..material_channels import capture
from . import dipole
from .contact import DATA


def build(count, folder, workers):
    workers = solver_workers(workers)
    dest = folder / f"quench55-{count}"
    dest.mkdir(parents=True, exist_ok=True)
    generate.initialize(capture.configuration(count, folder, workers))
    jobs = [
        (count, 55.0, j, dest)
        for j in range(113)
        if not (dest / f"55.0-{j}.json").exists()
    ]
    collect = partial(capture.sector, compare_old=False)
    for _ in generate.map_sectors(collect, jobs, workers, mp_context=get_context("fork")):
        pass
    data = capture.read_sectors(count, dest, (55.0,), compare_old=False)
    data["dipoles"] = dipole.calculate(count, data)["55.0"]
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False).encode()
    (DATA / f"open{count}-55.json.gz").write_bytes(gzip.compress(payload, mtime=0))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int, choices=(34, 36))
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=5)
    a = p.parse_args()
    build(a.count, a.folder, a.workers)
