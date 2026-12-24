"""One independently identifiable, restartable spin pair per target and partial wave."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)
import sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from rip_queue.data import sha
from rip_queue import transit_basis as tb

if __package__:
    from . import g_inner
else:
    import g_inner

a = tb.approach
ENERGY = dict(a=54.3943, b=54.3944, c=54.4)
PIVOT = (6, 5, 7)
GROUPS = {
    "pivot": PIVOT,
    "rest": [j for j in range(113) if j not in PIVOT],
    "tail": range(112, 32, -1),
    "upper": range(17, 33),
    "inner": [4, *range(8, 17), 3, 2, 1],
}


def config(k, n):
    if k not in ("A", "H") or n not in (0, 1, 4, 6, 7):
        raise ValueError((k, n))
    cfg = tb.config(34 if k == "A" else 36, "p2")
    cfg.counts = cfg.counts[:3] + (7,) + ((n,) if n else ())
    return cfg


def tasks(args):
    jobs = []
    for spec in args:
        key, n, tag, s = spec.split("-")
        n = int(n)
        config(key, n)
        js = GROUPS[s] if s in GROUPS else list(map(int, s.split(",")))
        if tag not in ENERGY or not set(js) <= set(range(113)):
            raise ValueError(spec)
        jobs.extend((key, n, ENERGY[tag], j) for j in js)
    if len(jobs) != len(set(jobs)):
        raise ValueError("Duplicate sector")
    return jobs


def name(key, n, e, j):
    return f"{key}{n}-{e:.4f}-{j}.npz"


def digest():
    return ":".join(
        sha(m.__file__)
        for m in (sys.modules[__name__], g_inner, tb, a, a.scattering, a.generate)
    )


def read(path, key, n, e, j):
    with np.load(path, allow_pickle=False) as rec:
        z = dict(rec)
    if (
        str(z["key"]),
        tuple(z["counts"]),
        float(z["energy"]),
        int(z["j"]),
        str(z["code"]),
    ) != (key, config(key, n).counts, e, j, digest()):
        raise ValueError(f"Stale wave {path}")
    if not np.max(z["defects"]) < 1.0e-7 or not np.isfinite(z["start"]).all():
        raise ArithmeticError(path)
    if 1 <= j <= 16:
        if (
            z["outgoing"].shape != (*z["start"].shape, 36)
            or not np.isfinite(z["outgoing"]).all()
        ):
            raise ArithmeticError("Pair columns")
    elif (j > 32) != all(v == "no-exchange" for v in z["methods"]):
        raise ValueError("Incorrect exchange")
    return z


def compute(folder, job):
    k, n, e, j = job
    path = folder / name(*job)
    if path.exists():
        read(path, *job)
        return "reused " + path.name
    t = time.monotonic()
    cfg = config(k, n)
    a.generate.initialize(cfg)
    grid, atom, pot = a.generate.GRID, a.generate.TARGET, a.generate.GREEN
    low = 1 <= j <= 16
    probes = a.packets(grid, atom, j, pot.ncut) if low else None
    raw = a.scattering.partial(
        grid,
        atom,
        e,
        j,
        poisson=pot,
        factorize=a.generate.FACTORIZE,
        exchange=j <= 32,
        direct_exchange=j <= 16,
        pair_probes=probes,
        inner_solver=g_inner.solve if low else None,
    )
    ix = [
        idx
        for idx, (i, l) in enumerate(raw["channels"])
        if atom[i].energy < atom[0].energy + e / a.readout.HARTREE_EV
    ]
    b = raw["S"][:, ix].copy()
    b[:, 0] += 1
    errors = [np.max(abs((abs(b) ** 2).sum(axis=1) - 1))]
    extra = {}
    if low:
        response = raw["pair_response"]
        test = np.diag(np.linspace(-0.11, 0.16, probes.shape[-1]))
        loaded = b + np.array([a.change(r, test)[ix] for r in response])
        errors.append(np.max(abs((abs(loaded) ** 2).sum(axis=1) - 1)))
        errors.extend(np.max(abs(r["green"] - r["green"].T)) for r in response)
        extra["outgoing"] = np.stack([r["outgoing"][ix] for r in response])
    if not np.max(errors) < 1.0e-7:
        raise ArithmeticError(errors)
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        n=len(atom),
        key=k,
        j=j,
        counts=cfg.counts,
        code=digest(),
        energy=e,
        labels=[raw["channels"][i] for i in ix],
        visible=a.generate.LOW,
        orbitals=[[o.l, o.index, o.energy] for o in atom],
        start=b,
        defects=errors,
        methods=raw["methods"],
        iterations=raw["iterations"],
        born=np.asarray(raw["born"])[ix],
        **extra,
    )
    read(tmp, *job)
    tmp.replace(path)
    return f"{path.name} {time.monotonic()-t:.1f} s, defect {max(errors):.3g}"


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True, parents=True)
    jobs = tasks(sys.argv[3:])
    with ProcessPoolExecutor(solver_workers(int(sys.argv[2]))) as pool:
        for fut in as_completed([pool.submit(compute, folder, job) for job in jobs]):
            print(fut.result(), flush=True)
