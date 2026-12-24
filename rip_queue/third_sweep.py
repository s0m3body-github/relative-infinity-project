"""Rescore all viable two-atom fits on the later observations without refitting."""

import sys
import json
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from . import third_debit as third
from .data import sha
from .g_return import jsonable


@lru_cache(maxsize=1)
def packets():
    return json.loads(third.FILE.read_bytes())


@lru_cache(maxsize=2)
def projections(atom):
    return [
        third.integrals.generate_projector(packets()[atom]["direct"], n)
        for n in (144, 320)
    ]


def score(job):
    i, f = job
    results = {}
    for atom, d in packets().items():
        blocks = {
            int(j): [
                (a, l, [complex(*v) for v in pair], first) for a, l, pair, first in row
            ]
            for j, row in d["blocks"].items()
        }
        third.debit(atom, blocks, f)
        results[atom] = third.measure(
            d["direct"], blocks, projections(atom), third.readings()
        )
    return jsonable(dict(index=i, scores=results))


def eligible(path):
    for i, line in enumerate(path.read_bytes().splitlines()):
        f = json.loads(line)
        if f["worst"] <= 1 and f["remaining"] >= 0:
            yield i, f


if __name__ == "__main__":
    source, dest = map(Path, sys.argv[1:])
    parents = dict(source=sha(source), waves=sha(third.FILE))
    with dest.open("x") as out, ProcessPoolExecutor(20) as pool:
        for record in pool.map(score, eligible(source)):
            print(
                json.dumps(dict(**parents, **record), allow_nan=False),
                file=out,
                flush=True,
            )
