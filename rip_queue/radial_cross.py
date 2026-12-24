"""All eight s,p,d radial choices at J=5 on seven g functions."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import time, sys
import numpy as np
from rip_queue.data import sha

if __package__:
    from . import radial_wave as w
else:
    import radial_wave as w


def config(k):
    if len(k) != 3 or not set(k) <= set("AH"):
        raise ValueError(k)
    parents = {key: w.config(key, 7) for key in "AH"}
    cfg = w.config("A", 7)
    cfg.counts = tuple(parents[tag].counts[i] for i, tag in enumerate(k)) + (7, 7)
    return cfg


def read(path, k):
    with np.load(path, allow_pickle=False) as rec:
        z = dict(rec)
    if (
        str(z["key"]),
        tuple(z["counts"]),
        float(z["energy"]),
        int(z["j"]),
        str(z["code"]),
    ) != (k, config(k).counts, 54.4, 5, sha(__file__) + ":" + w.digest()):
        raise ValueError("Wrong single-wave probe")
    if not max(z["defects"]) < 1e-7 or not np.isfinite(z["outgoing"]).all():
        raise ArithmeticError("Flux")
    return z


def run(folder, k):
    path = folder / f"{k}.npz"
    start = time.monotonic()
    if path.exists():
        read(path, k)
        return path.name + " already saved"
    cfg = config(k)
    a = w.a
    a.generate.initialize(cfg)
    grid, atom, pot = a.generate.GRID, a.generate.TARGET, a.generate.GREEN
    probes = a.packets(grid, atom, 5, pot.ncut)
    raw = a.scattering.partial(
        grid,
        atom,
        54.4,
        5,
        poisson=pot,
        factorize=a.generate.FACTORIZE,
        direct_exchange=True,
        pair_probes=probes,
        inner_solver=w.g_inner.solve,
    )
    ix = [
        idx
        for idx, (i, l) in enumerate(raw["channels"])
        if atom[i].energy < atom[0].energy + 54.4 / a.readout.HARTREE_EV
    ]
    b = raw["S"][:, ix].copy()
    b[:, 0] += 1
    response = raw["pair_response"]
    test = np.diag(np.linspace(-0.11, 0.16, probes.shape[-1]))
    loaded = b + np.array([a.change(r, test)[ix] for r in response])
    errors = [np.max(abs((abs(u) ** 2).sum(axis=1) - 1)) for u in (b, loaded)]
    errors.extend(np.max(abs(r["green"] - r["green"].T)) for r in response)
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        n=len(atom),
        key=k,
        j=5,
        counts=cfg.counts,
        code=sha(__file__) + ":" + w.digest(),
        energy=54.4,
        labels=[raw["channels"][i] for i in ix],
        visible=a.generate.LOW,
        orbitals=[[o.l, o.index, o.energy] for o in atom],
        start=b,
        defects=errors,
        methods=raw["methods"],
        iterations=raw["iterations"],
        born=np.asarray(raw["born"])[ix],
        outgoing=np.stack([r["outgoing"][ix] for r in response]),
    )
    read(tmp, k)
    tmp.replace(path)
    return f"{path.name} {time.monotonic()-start:.1f} s, defect {max(errors):.3g}"


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(solver_workers(int(sys.argv[2]))) as pool:
        for fut in as_completed([pool.submit(run, dest, k) for k in sys.argv[3:]]):
            print(fut.result(), flush=True)
