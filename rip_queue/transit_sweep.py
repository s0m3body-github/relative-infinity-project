"""Refit each finite-response mechanism on the union of previously selected launches."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import numpy as np
from . import transit_panel as tp
from .data import sha

RULES = tp.tr.RULES
FAMILIES = (0, 8, 9, 10, 11)
SEEDS = [
    tp.ROOT / f"hydrogen-geometry-{k}.json"
    for k in ("stress", "all", "pair", "price", "screen")
]


def bank(expand):
    ids = set()
    for path in SEEDS if expand else SEEDS[:1]:
        for v in json.loads(path.read_bytes())["cases"].values():
            for i, _ in v.get("weights", []):
                if tp.rp.RESOLVED[i % 192] and tp.rp.MODE[i % 192] != 3:
                    ids.add(i % tp.STRIDE)
    return np.array(sorted(ids))


def stamp(folder, extra, beam):
    ref = json.loads(tp.CHECK.read_bytes())["points"]
    for t in ref.values():
        for j, h in t["inputs"].items():
            if sha(tp.st.gd.expected(beam, t["n"], t["energy"], int(j))) != h:
                raise ValueError("Wrong detector")
    return {
        **tp.fm.stamp(folder, extra),
        **{
            p.name: sha(p)
            for p in (
                Path(__file__),
                Path(tp.tr.__file__),
                Path(tp.__file__),
                Path(tp.gp.__file__),
                tp.CHECK,
                *SEEDS,
            )
        },
    }


def run(job):
    i, laws, inputs, out = job
    path = tp.fm.paths / f"{i:03d}.npz"
    fit = sha(path)
    final = out / path.name
    if final.exists():
        with np.load(final, allow_pickle=False) as rec:
            if (
                str(rec["fit"]) != fit
                or json.loads(str(rec["inputs"])) != inputs
                or not np.array_equal(rec["laws"], laws)
            ):
                raise ValueError("Stale sweep")
        return
    with np.load(path, allow_pickle=False) as rec:
        if json.loads(str(rec["inputs"])) != tp.fm.spin.reference:
            raise ValueError("Stale strength")
        rates = rec["rate"][laws]
    shape = tp.rp.SHAPES[i]
    x, w = tp.gp.plan(shape)
    w = w[list(FAMILIES)]
    use = w.sum(axis=0) > 0
    data, a, c, p, err = tp.read(shape, laws, rates, x[use], w[:, use], RULES)
    tmp = final.with_suffix(".tmp.npz")
    np.savez(
        tmp,
        index=i,
        inputs=json.dumps(inputs),
        fit=fit,
        rates=rates,
        laws=laws,
        data=data,
        defect=err,
    )
    tmp.replace(final)


def jobs(inputs, out):
    ids = bank(True)
    return [
        (int(i), ids[ids // 192 == i] % 192, inputs, out) for i in np.unique(ids // 192)
    ]


def study(folder, extra, source, beam, out, workers):
    out.mkdir(exist_ok=True, parents=True)
    inputs = stamp(folder, extra, beam)
    tasks = jobs(inputs, out)
    with ProcessPoolExecutor(
        solver_workers(workers),
        initializer=tp.init,
        initargs=(folder, extra, source, beam),
    ) as pool:
        for i, _ in enumerate(pool.map(run, tasks), 1):
            if i % 5 == 0 or i == len(tasks):
                print(i, len(tasks), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("workers", type=int)
    study(**vars(parser.parse_args()))
