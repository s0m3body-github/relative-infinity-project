"""Re-evaluate each calibrated rule on the neighboring energy packets."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from . import resolved_paths as rp
from . import kinetic_score as ks
from .data import sha

ds = rp.ds
WIDTHS = (0.01, 0.025, 0.05)


def fold(a, b, c):
    v = (a + 2 * b + c) / 4
    if not np.isfinite(v).all() or np.min(v[..., 1]) <= 0:
        raise ValueError("Invalid beam counts")
    return v


def offsets():
    return [(n, round(54.4 + u, 3)) for n in (34, 36) for h in WIDTHS for u in (-h, h)]


def stamp(folder, extra):
    d = rp.stamp(folder, extra)
    for p in (
        __file__,
        ks.__file__,
        ks.pool.__file__,
        ks.ab.__file__,
        ks.ab.radial_supply.__file__,
    ):
        d[Path(p).name] = sha(p)
    for n, e in offsets():
        for j in ks.pool.WIDE:
            p = extra / ds.sw.ar.a.name(n, e, j)
            d[p.name] = sha(p)
        raw = ds.sw.LOCAL.parent / "beam" / f"n{n}-r40"
        d[f"raw-{n}-{e:g}"] = [sha(raw / f"{e:g}-{j}.json") for j in range(113)]
    return d


def init(nodes, extra):
    global directory, beams
    directory = nodes
    beams = {(n, e): ks.Offset(extra, n, e) for n, e in offsets()}


def run(i):
    path = directory / f"{i:03d}.npz"
    with np.load(path, allow_pickle=False) as rec:
        rate = rec["rate"]
        ids = np.flatnonzero(rate > 0)
        if i == 0:
            ids = np.union1d(ids, np.flatnonzero(rate == 0)[:1])
        center = rec["angular"][ids]
    a = np.empty((len(ids), len(WIDTHS), 2, 106, 2))
    defect = 0.0
    if len(ids):
        for j, n in enumerate((34, 36)):
            for k, width in enumerate(WIDTHS):
                pair = []
                for u in (-width, width):
                    p = rp.Profile(beams[n, round(54.4 + u, 3)], rp.SHAPES[i])
                    pair.append(p.counts(*p.change(ids, rate[ids])))
                    defect = max(defect, p.max_defect)
                a[:, k, j] = fold(pair[0], center[:, j], pair[1])
    return dict(ids=ids, angular=a, defect=defect, fit=sha(path))


def study(folder, extra, nodes, output, workers):
    inputs = stamp(folder, extra)
    expected = rp.stamp(folder, extra)
    output.mkdir(exist_ok=True, parents=True)
    pending = []
    for i in range(len(rp.SHAPES)):
        path = nodes / f"{i:03d}.npz"
        if not path.exists():
            continue
        with np.load(path, allow_pickle=False) as rec:
            if int(rec["index"]) != i or json.loads(str(rec["inputs"])) != expected:
                raise ValueError(f"Stale {path}")
        target = output / path.name
        if target.exists():
            with np.load(target, allow_pickle=False) as rec:
                if (
                    str(rec["fit"]) != sha(path)
                    or json.loads(str(rec["inputs"])) != inputs
                ):
                    raise ValueError(f"Stale {target}")
        else:
            pending.append(i)
    print("New beam files", len(pending), flush=True)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(nodes, extra)
    ) as pool:
        for j, (i, result) in enumerate(
            zip(pending, pool.map(run, pending), strict=True), 1
        ):
            path = output / f"{i:03d}.npz"
            temp = path.with_suffix(".tmp.npz")
            np.savez_compressed(temp, inputs=json.dumps(inputs), **result)
            temp.replace(path)
            if j % 40 == 0:
                print(j, len(pending), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "extra", "nodes", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("workers", type=int)
    study(**vars(parser.parse_args()))
