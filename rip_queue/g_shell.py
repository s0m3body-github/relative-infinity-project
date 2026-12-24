"""Matched g calculations outside the local return, on the original mesh."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rip_queue.data import sha


from rip_queue import transit_basis as tb

a = tb.approach
E = 54.4


def config(key, g=4):
    if key not in ("A", "H") or g not in (0, 1, 4):
        raise ValueError((key, g))
    cfg = tb.config(34 if key == "A" else 36, "p2")
    cfg.counts = cfg.counts[:3] + (7,) + ((g,) if g else ())
    return cfg


def jobs(stage):
    groups = {"outside": range(112, 32, -1), "upper": range(17, 33), "core": [0]}
    return [(k, j) for j in groups[stage] for k in ("H", "A")]


def read(path, key, j):
    with np.load(path, allow_pickle=False) as rec:
        q = dict(rec)
    if (
        str(q["key"]),
        int(q["j"]),
        float(q["energy"]),
        tuple(q["counts"]),
        str(q["code"]),
    ) != (key, j, E, config(key).counts, sha(__file__)):
        raise ValueError("Stale sector")
    if not max(abs((abs(q["start"]) ** 2).sum(axis=1) - 1)) <= 2.0e-6:
        raise ArithmeticError("Flux")
    return q


def compute(task):
    folder, key, j = task
    start = time.monotonic()
    path = folder / f"{key}-{j}.npz"
    if path.exists():
        read(path, key, j)
        return "reused " + path.name
    cfg = config(key)
    a.generate.initialize(cfg)
    grid, atom, pot = a.generate.GRID, a.generate.TARGET, a.generate.GREEN
    raw = a.scattering.partial(
        grid,
        atom,
        E,
        j,
        poisson=pot,
        factorize=a.generate.FACTORIZE,
        direct_exchange=j <= 4,
        exchange=j <= 32,
    )
    ix = [
        k
        for k, (i, l) in enumerate(raw["channels"])
        if atom[i].energy < atom[0].energy + E / a.readout.HARTREE_EV
    ]
    b = raw["S"][:, ix].copy()
    b[:, 0] += 1
    defect = float(max(abs((abs(b) ** 2).sum(axis=1) - 1)))
    if not defect <= 2.0e-6:
        raise ArithmeticError("Flux")
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        n=len(atom),
        key=key,
        j=j,
        counts=cfg.counts,
        code=sha(__file__),
        energy=E,
        labels=[raw["channels"][i] for i in ix],
        visible=a.generate.LOW,
        orbitals=[[o.l, o.index, o.energy] for o in atom],
        start=b,
        methods=raw["methods"],
        iterations=raw["iterations"],
        defects=[defect],
        born=np.asarray(raw["born"])[ix],
    )
    tmp.replace(path)
    read(path, key, j)
    return f"{path.name} {time.monotonic()-start:.1f} s, defect {defect:.3g}"


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True, parents=True)

    workers = int(sys.argv[2])
    part, nparts = map(int, sys.argv[3:5])
    assert 0 <= part < nparts
    tasks = [
        (folder, k, j) for stage in sys.argv[5:] for k, j in jobs(stage)[part::nparts]
    ]
    with ProcessPoolExecutor(solver_workers(workers)) as pool:
        for record in pool.map(compute, tasks):
            print(record, flush=True)
