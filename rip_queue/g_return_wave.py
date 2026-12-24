"""All open exits and pair responses on both targets with the added g channel."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from rip_queue.data import sha

if __package__:
    from . import g_shell as g, g_inner
else:
    import g_shell as g, g_inner

a, E = g.a, g.E
ORDER = (6, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 3, 2, 1)


def digest():
    return ":".join(sha(f) for f in (__file__, g.__file__, g_inner.__file__))


def read(path, key, j, size=4):
    with np.load(path, allow_pickle=False) as rec:
        w = dict(rec)
    if (
        str(w["key"]),
        int(w["j"]),
        float(w["energy"]),
        tuple(w["counts"]),
        str(w["code"]),
    ) != (key, j, E, g.config(key, size).counts, digest()):
        raise ValueError("Stale sector")
    if not np.max(w["defects"]) < 1.0e-7 or not np.isfinite(w["outgoing"]).all():
        raise ArithmeticError("Unbalanced sector")
    return w


def compute(task):
    folder, key, j, size = task
    start = time.monotonic()
    path = folder / f"{key}{size}-{j}.npz"
    if path.exists():
        read(path, key, j, size)
        return "reused " + path.name
    cfg = g.config(key, size)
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
        inner_solver=g_inner.solve,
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
        code=digest(),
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
    read(path, key, j, size)
    return f"{path.name} {probes.shape[1]} inner rows, {time.monotonic()-start:.1f} s, defect {max(errors):.3g}"


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True, parents=True)

    workers = int(sys.argv[2])
    jobs = []
    for arg in sys.argv[3:]:
        key, size, subset = arg.split("-")
        choices = ORDER if subset == "all" else [int(j) for j in subset.split(",")]
        if not set(choices).issubset(ORDER):
            raise ValueError("Unexpected partial wave")
        jobs.extend((folder, key, j, int(size)) for j in choices)
    if len(jobs) != len(set(jobs)):
        raise ValueError("Duplicated job")
    with ProcessPoolExecutor(solver_workers(workers)) as pool:
        for record in pool.map(compute, jobs):
            print(record, flush=True)
