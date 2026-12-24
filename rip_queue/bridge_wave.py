"""Complete the crossed s,p,d radial and f angular choices at fixed carrier energy."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rip_queue import transit_basis as tb
from rip_queue.data import sha

a = tb.approach
E = 54.4
SPLIT = {1: [6, 5, 9], 2: [7, 4, 8]}


def counts(key):
    x = tb.config(34, "p2").counts
    y = tb.config(36, "p2").counts
    options = {"A": x, "B": y, "L": x[:3], "H": y + x[3:]}
    if key not in options:
        raise ValueError(key)
    return options[key]


def config(key):
    cfg = tb.config(36, "p2")
    cfg.counts = counts(key)
    return cfg


def read(path, key, j):
    with np.load(path, allow_pickle=False) as rec:
        w = dict(rec)
    if (
        str(w["key"]),
        int(w["j"]),
        float(w["energy"]),
        tuple(w["counts"]),
        str(w["code"]),
    ) != (key, j, E, counts(key), sha(__file__)):
        raise ValueError("Stale sector")
    if not np.max(w["defects"]) < 1.0e-7 or not np.isfinite(w["outgoing"]).all():
        raise ArithmeticError("Unbalanced sector")
    return w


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
    probes = a.packets(grid, atom, j, pot.ncut)
    raw = a.scattering.partial(
        grid,
        atom,
        E,
        j,
        poisson=pot,
        factorize=a.generate.FACTORIZE,
        direct_exchange=True,
        pair_probes=probes,
    )
    ix = [
        k
        for k, (i, l) in enumerate(raw["channels"])
        if atom[i].energy < atom[0].energy + E / a.readout.HARTREE_EV
    ]
    b = raw["S"][:, ix].copy()
    b[:, 0] += 1
    response = raw["pair_response"]
    test = np.diag(np.linspace(-0.11, 0.16, probes.shape[-1]))
    loaded = b + np.array([a.change(r, test)[ix] for r in response])
    errors = [np.max(abs((abs(z) ** 2).sum(axis=1) - 1)) for z in (b, loaded)]
    errors.extend(np.max(abs(r["green"] - r["green"].T)) for r in response)
    outgoing = np.stack([r["outgoing"][ix] for r in response])
    if not np.isfinite(outgoing).all() or not np.max(errors) < 1.0e-7:
        raise ArithmeticError(errors)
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
        outgoing=outgoing,
        defects=errors,
        born=np.asarray(raw["born"])[ix],
    )
    tmp.replace(path)
    read(path, key, j)
    return f"{path.name} {probes.shape[1]} inner rows, {time.monotonic()-start:.1f} s, defect {max(errors):.3g}"


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True, parents=True)
    jobs = [(folder, sys.argv[2], int(j)) for j in sys.argv[4:]]
    with ProcessPoolExecutor(solver_workers(int(sys.argv[3]))) as pool:
        for record in pool.map(compute, jobs):
            print(record, flush=True)
