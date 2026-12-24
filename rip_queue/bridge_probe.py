"""Independent background solve without the return probes. Start with GMRES."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

from pathlib import Path
import sys, time
from concurrent.futures import ProcessPoolExecutor
from rip_queue import transit_basis as tb
from rip_queue.data import sha

a = tb.approach
KEYS = ("repeat", "g", "high", "low")


def config(key):
    cfg = tb.config(36 if key in ("high", "repeat") else 34, "p2")
    if key in ("low", "high"):
        cfg.counts = cfg.counts[:3] + (4,)
    elif key == "g":
        cfg.counts += (4,)
    elif key == "repeat":
        cfg.counts += (7,)
    else:
        raise ValueError(key)
    return cfg


def compute(task):
    folder, key = task
    start = time.monotonic()
    cfg = config(key)
    a.generate.initialize(cfg)
    # Keep both the iteration count and the possible direct fallback visible.
    row = a.scattering.partial(
        a.generate.GRID,
        a.generate.TARGET,
        54.4,
        6,
        poisson=a.generate.GREEN,
        factorize=a.generate.FACTORIZE,
        direct_exchange=False,
    )
    col = row["S"].copy()
    col[:, 0] += 1
    defect = float(max(abs((abs(col) ** 2).sum(axis=1) - 1)))
    if not defect < 2.0e-6:
        raise ArithmeticError("Flux")
    result = dict(
        key=key,
        counts=cfg.counts,
        code=sha(__file__),
        methods=row["methods"],
        iterations=row["iterations"],
        defect=defect,
        visible=a.generate.LOW,
        columns=[
            [
                i,
                l,
                [[float(z.real), float(z.imag)] for z in col[:, k]],
                float(row["born"][k].imag),
            ]
            for k, (i, l) in enumerate(row["channels"])
            if i in a.generate.LOW
        ],
    )
    a.generate.save_json(folder / (key + ".json"), result)
    return key, result["methods"], defect, time.monotonic() - start


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(solver_workers(4)) as pool:
        for record in pool.map(compute, [(folder, k) for k in KEYS]):
            print(record, flush=True)
