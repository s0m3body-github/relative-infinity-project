"""Independent storage paths for the two spin states on a fixed grid."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from . import echo_bounds as eb
from . import echo_trials as et
from .data import save, sha
from .g_return import jsonable

es = et.es
CUTS = eb.ROWS[:16]
LOOP = np.repeat(np.arange(len(es.LOOPS)), len(et.GRID))
RATE = np.tile(et.GRID, len(es.LOOPS))
PAD = 1e-10


def columns(prof, f):
    return prof.counts(f)[:, CUTS, 0]


def intersection(a, low, hi):
    """Match sums in a closed box. Recheck hits after the padded tree search."""
    half = (hi - low) * 0.5
    x = ((low + half) - a[:, 0]) / half
    y = a[:, 1] / half
    hits = cKDTree(x).sparse_distance_matrix(
        cKDTree(y), 1 + 1e-8, p=np.inf, output_type="ndarray"
    )
    i, j = hits["i"], hits["j"]
    z = a[i, 0] + a[j, 1]
    return np.column_stack((i, j))[((z >= low) & (z <= hi)).all(axis=1)]


def init(folder, extra, n):
    global det
    det = et.search.Detector(folder, extra, n, 54.4)


def split(p):
    # Subtract half the unmodified counts from each one-spin change.
    # This arbitrary allocation cancels in every physical sum.
    f, _ = et.factors(p.shape, p.activity, 54.4, LOOP, np.zeros_like(LOOP), RATE)
    base = p.counts(np.ones_like(f[:1]))[:, eb.ROWS]
    return np.stack(
        [
            p.counts(np.where(mask, f, 1.0))[:, eb.ROWS] - 0.5 * base
            for mask in es.SPINS[1:]
        ],
        axis=1,
    )


def run(i):
    return split(det.profile(es.SHAPES[i]))


def solve(a, rows):
    """Reject single choices lacking even an independently best partner for one edge."""
    lo, hi = np.array(
        [(rows[i]["lower"] - PAD, rows[i]["upper"] + PAD) for i in eb.ROWS]
    ).T
    if not all(rows[i]["priority"] for i in eb.ROWS) or not np.isfinite(a).all():
        raise ValueError("Invalid data")
    ids = [np.arange(len(a)), np.arange(len(a))]
    history = []
    # Relax each measurement independently. Retain every possible joint match.
    while True:
        before = list(map(len, ids))
        if min(before) == 0:
            break
        for s in (0, 1):
            if not len(ids[1 - s]):
                break

            def margin(t):
                x = a[ids[t], t]
                return np.stack(
                    (x[:, :, 0] - lo * x[:, :, 1], hi * x[:, :, 1] - x[:, :, 0]),
                    axis=-1,
                )

            best = margin(1 - s).max(axis=0)
            ids[s] = ids[s][np.all(margin(s) + best >= -1e-12, axis=(1, 2))]
        history.append(list(map(len, ids)))
        if before == history[-1]:
            break
    result = {"per_spin": len(a), "pairs": len(a) ** 2, "remaining": history}
    if not min(map(len, ids)):
        return dict(result, matches=0)
    # Pad the shorter index list only for the tree interface.
    size = max(map(len, ids))
    b = np.stack(
        [a[np.resize(x, size), s, : len(CUTS), 0] for s, x in enumerate(ids)], axis=1
    )
    pairs = intersection(b, lo[: len(CUTS)], hi[: len(CUTS)])
    i, j = pairs[(pairs < np.array(list(map(len, ids)))).all(axis=1)].T
    i, j = ids[0][i], ids[1][j]
    z = a[i, 0] + a[j, 1]
    if np.any(z[:, :, 1] <= 0):
        raise ArithmeticError("Nonpositive count")
    y = z[:, :, 0] / z[:, :, 1]
    good = ((y >= lo) & (y <= hi)).all(axis=1)
    return dict(
        result,
        direct_after_pruning=len(i),
        matches=int(good.sum()),
        examples=np.column_stack((i, j))[good][:10],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    p.add_argument("--extra", type=Path)
    args = p.parse_args()
    inputs = et.stamp(args.folder, args.extra)
    for name in (__file__, eb.__file__):
        inputs[Path(name).name] = sha(name)
    rows = json.loads(es.sw.RECORD.read_bytes())["interior"]["measurements"]["54.4"]
    a = np.empty((len(es.SHAPES), len(RATE), 2, len(eb.ROWS), 2))
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.n),
    ) as pool:
        for i, v in enumerate(pool.map(run, range(len(es.SHAPES)))):
            a[i] = v
    result = solve(a.reshape(-1, *a.shape[2:]), rows)
    print(result, flush=True)
    save(args.out, jsonable({"inputs": inputs, "n": args.n, "result": result}))
