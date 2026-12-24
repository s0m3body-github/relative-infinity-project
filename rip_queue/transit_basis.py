"""Recompute the J=13 pair column on nested hydrogen continuum spaces."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from . import approach
from .data import sha

ENERGIES = (54.3943, 54.3944)
CHANGES = (
    (36, "p1"),
    (36, "p2"),
    (34, "p1"),
    (34, "p2"),
    (36, "s1"),
    (36, "d1"),
    (34, "f0"),
    (36, "f7"),
    (36, "all1"),
    (36, "all2"),
    (34, "all1"),
    (34, "all2"),
)


def config(n, k):
    if n not in (34, 36) or (k != "base" and (n, k) not in CHANGES):
        raise ValueError((n, k))
    cfg = approach.solve.configuration(n, 40, Path("."))
    levels = list(cfg.counts)
    if k == "f7":
        levels.append(7)
    elif k == "f0":
        levels.pop()
    elif k.startswith("all"):
        levels = [q + int(k[-1]) for q in levels]
    elif k != "base":
        levels["spd".index(k[0])] += int(k[1])
    cfg.counts = tuple(levels)
    return cfg


def tasks():
    return [(n, k, e, 13) for n, k in CHANGES for e in ENERGIES]


def path(folder, n, k, e, j):
    return folder / f"parent-{n}-{k}-{e}-j{j}.npz"


def compute(task):
    folder, n, k, e, j = task
    dest = path(*task)
    cfg = config(n, k)
    if dest.exists():
        with np.load(dest, allow_pickle=False) as rec:
            if (
                tuple(rec["counts"]) != cfg.counts
                or rec["energy"] != e
                or str(rec["code"]) != sha(__file__)
                or not float(rec["defect"]) < 1e-7
            ):
                raise ValueError("Stale sector")
        return dest.name
    approach.generate.initialize(cfg)
    grid, atom, pot = (
        approach.generate.GRID,
        approach.generate.TARGET,
        approach.generate.GREEN,
    )
    probes = approach.packets(grid, atom, j, pot.ncut)
    raw = approach.scattering.partial(
        grid,
        atom,
        e,
        j,
        poisson=pot,
        factorize=approach.generate.FACTORIZE,
        direct_exchange=True,
        pair_probes=probes,
    )
    opened = [
        k
        for k, (i, l) in enumerate(raw["channels"])
        if atom[i].energy < atom[0].energy + e / approach.readout.HARTREE_EV
    ]
    start = raw["S"][:, opened].copy()
    start[:, 0] += 1
    response = raw["pair_response"]
    test = np.diag(np.linspace(-0.11, 0.16, probes.shape[-1]))
    loaded = start + np.array([approach.change(r, test)[opened] for r in response])
    errors = [np.max(abs((abs(z) ** 2).sum(axis=1) - 1)) for z in (start, loaded)]
    errors.extend(np.max(abs(r["green"] - r["green"].T)) for r in response)
    outgoing = np.stack([r["outgoing"][opened] for r in response])
    if not np.all(np.isfinite(outgoing)) or not np.max(errors) < 1e-7:
        raise ArithmeticError(errors)
    tmp = dest.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        n=n,
        counts=cfg.counts,
        energy=e,
        j=j,
        code=sha(__file__),
        approach=sha(approach.__file__),
        labels=[raw["channels"][i] for i in opened],
        visible=approach.generate.LOW,
        orbitals=[[o.l, o.index, o.energy] for o in atom],
        start=start,
        outgoing=outgoing,
        defect=np.max(errors),
    )
    tmp.replace(dest)
    return dest.name


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("workers", type=int)
    args = p.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(solver_workers(args.workers)) as pool:
        for i, k in enumerate(
            pool.map(compute, [(args.folder, *t) for t in tasks()]), 1
        ):
            print(i, len(tasks()), k, flush=True)
