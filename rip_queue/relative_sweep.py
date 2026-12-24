"""Repeat the hydride calculation on two workers with overlapping basis controls."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import json
import sys
from .relative_motion import run


def task(args):
    n, r = args
    return run(n, r)


def cases(shard):
    radii = (
        0.25,
        0.375,
        0.5,
        0.625,
        0.75,
        0.875,
        1.0,
        1.125,
        1.25,
        1.5,
        1.75,
        2.0,
        2.5,
        3.0,
        4.0,
        5.0,
        6.0,
        8.0,
        12.0,
        16.0,
    )
    return list(product((16, 44, 72, 100, 128, 142), radii))[shard::2] + [
        (142, 1.0),
        (142, 2.0),
    ]


if __name__ == "__main__":
    with Path(sys.argv[1]).open("x") as out, ProcessPoolExecutor(22) as pool:
        for record in pool.map(task, cases(int(sys.argv[2]))):
            print(json.dumps(record, allow_nan=False), file=out, flush=True)
