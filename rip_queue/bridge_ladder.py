"""Hold the s,p,d functions fixed while changing only the f dimension at J=6."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

from pathlib import Path
import sys, time
from concurrent.futures import ProcessPoolExecutor
from rip_queue import transit_basis as tb
from rip_queue.data import sha

a = tb.approach


def plan():
    return [(k, i) for i in (10, 9, 8, 6, 5, 3, 2, 1) for k in ("B", "L")]


def config(k, i):
    if k not in ("L", "B") or i not in range(1, 11):
        raise ValueError((k, i))
    cfg = tb.config(36 if k == "B" else 34, "p2")
    cfg.counts = cfg.counts[:3] + (i,)
    return cfg


def compute(task):
    folder, k, i = task
    start = time.monotonic()
    cfg = config(k, i)
    gen = a.generate
    gen.initialize(cfg)
    row = a.scattering.partial(
        gen.GRID,
        gen.TARGET,
        54.4,
        6,
        poisson=gen.GREEN,
        factorize=gen.FACTORIZE,
        direct_exchange=False,
    )
    col = row["S"].copy()
    col[:, 0] += 1
    defect = float(max(abs((abs(col) ** 2).sum(axis=1) - 1)))
    if not defect < 2.0e-6:
        raise ArithmeticError("Flux")
    limit = gen.TARGET[0].energy + 54.4 / a.readout.HARTREE_EV
    result = dict(
        key=k,
        counts=cfg.counts,
        code=sha(__file__),
        methods=row["methods"],
        iterations=row["iterations"],
        defect=defect,
        visible=gen.LOW,
        orbitals=[[o.l, o.index, o.energy] for o in gen.TARGET],
        columns=[
            [n, l, [[float(z.real), float(z.imag)] for z in col[:, j]]]
            for j, (n, l) in enumerate(row["channels"])
            if gen.TARGET[n].energy < limit
        ],
    )
    gen.save_json(folder / f"{k}-{i}.json", result)
    return k, i, result["methods"], defect, time.monotonic() - start


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(solver_workers(4)) as pool:
        for record in pool.map(compute, [(folder, k, i) for k, i in plan()]):
            print(record, flush=True)
