"""Complete the two additional target backgrounds. Retain all open spin columns."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rip_queue.data import sha

if __package__:
    from . import bridge_wave as w
else:
    import bridge_wave as w

a = w.a
STAGES = ("direct", "middle", "outer", "small")


def jobs(host, stage):
    if host not in (1, 2) or stage not in STAGES:
        raise ValueError((host, stage))
    if stage == "direct":
        return [("H", j) for j in ([3, 0] if host == 1 else [2, 1])]
    if stage == "middle":
        return [("H", j) for j in range(9 + host, 33, 2)]
    if stage == "small":
        return [("L", j) for j in [3, 2, 1, 0, *range(10, 33)][host - 1 :: 2]]
    return [(k, j) for j in range(32 + host, 113, 2) for k in "HL"]


def read(path, key, j):
    with np.load(path, allow_pickle=False) as rec:
        q = dict(rec)
    if (
        str(q["key"]),
        int(q["j"]),
        float(q["energy"]),
        tuple(q["counts"]),
        str(q["code"]),
    ) != (key, j, w.E, w.counts(key), sha(__file__)):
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
    cfg = w.config(key)
    a.generate.initialize(cfg)
    grid, atom, pot = a.generate.GRID, a.generate.TARGET, a.generate.GREEN
    raw = a.scattering.partial(
        grid,
        atom,
        w.E,
        j,
        poisson=pot,
        factorize=a.generate.FACTORIZE,
        direct_exchange=j <= 4,
        exchange=j <= 32,
    )
    ix = [
        k
        for k, (i, l) in enumerate(raw["channels"])
        if atom[i].energy < atom[0].energy + w.E / a.readout.HARTREE_EV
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
        energy=w.E,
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
    tasks = [(folder, k, j) for k, j in jobs(int(sys.argv[2]), sys.argv[3])]
    with ProcessPoolExecutor(solver_workers(int(sys.argv[4]))) as pool:
        for record in pool.map(compute, tasks):
            print(record, flush=True)
