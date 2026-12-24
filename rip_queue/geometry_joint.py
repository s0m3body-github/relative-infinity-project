"""Recompute the full folded hydrogen panel for pricing mixed radial laws."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from . import geometry_paths as gp
from .data import sha


def labels():
    rows = gp.ds.rows()
    return [
        (u, n, j)
        for u in (0.0, 0.01, 0.025, 54)
        for n in gp.fm.BOTH
        for j, r in enumerate(rows["54" if u == 54 else "54.4"])
        if r["priority"]
    ]


def stamp(folder, extra):
    return {
        **gp.fm.rb.stamp(folder, extra),
        **{p.name: sha(p) for p in (Path(__file__), Path(gp.__file__), gp.ROOT)},
    }


def run(job):
    i, out, inputs = job
    path = gp.paths / f"{i:03d}.npz"
    final = out / path.name
    fit = sha(path)
    if final.exists():
        with np.load(final, allow_pickle=False) as rec:
            if (
                int(rec["index"]) != i
                or str(rec["fit"]) != fit
                or json.loads(str(rec["inputs"])) != inputs
            ):
                raise ValueError("Stale result")
        return
    with np.load(path, allow_pickle=False) as rec:
        if int(rec["index"]) != i or json.loads(str(rec["inputs"])) != gp.reference:
            raise ValueError("Stale strengths")
        rates = rec["rate"]
        laws = np.flatnonzero(rates > 0)
        if i == 0:
            laws = np.union1d(laws, np.flatnonzero(rates == 0)[:1])
        center = rec["angular"][laws]
    worst = 0.0
    result = {}
    if len(laws):
        shape = gp.rp.SHAPES[i]
        x, w = gp.plan(shape)
        data = {}
        for k, d in gp.det.items():
            data[k], err = gp.readout(d, shape, laws, rates[laws], x, w)
            worst = max(worst, err)
        for h, n in enumerate(gp.fm.BOTH):
            c = data[n, 0] = data[n, 54.4]
            np.testing.assert_allclose(c[0], center[:, h], rtol=0.0, atol=2e-9)
            for u in (0.01, 0.025):
                data[n, u] = gp.fm.rb.fold(
                    data[n, round(54.4 - u, 3)], c, data[n, round(54.4 + u, 3)]
                )
        result["counts"] = np.stack(
            [data[n, u][:, :, j] for u, n, j in labels()], axis=2
        )
    tmp = final.with_suffix(".tmp.npz")
    np.savez(
        tmp,
        index=i,
        inputs=json.dumps(inputs),
        ids=laws,
        fit=fit,
        defect=worst,
        **result,
    )
    tmp.replace(final)


def study(folder, extra, nodes, out, workers):
    out.mkdir(exist_ok=True, parents=True)
    inputs = stamp(folder, extra)
    jobs = [(i, out, inputs) for i in range(len(gp.rp.SHAPES))]
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=gp.init, initargs=(folder, extra, nodes)
    ) as pool:
        for i, _ in enumerate(pool.map(run, jobs), 1):
            if i % 10 == 0:
                print(i, len(jobs), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "nodes", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("workers", type=int)
    study(**vars(parser.parse_args()))
