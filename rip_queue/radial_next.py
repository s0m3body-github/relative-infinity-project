"""An extra h or g function on the two J=6 calculations."""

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


def config(k, t):
    cfg = w.config(k, 7)
    if t == "g":
        cfg.counts = cfg.counts[:-1] + (8,)
    elif t == "h":
        cfg.counts = cfg.counts + (1,)
    else:
        raise ValueError(t)
    return cfg


def read(path, k, t):
    with np.load(path, allow_pickle=False) as rec:
        z = dict(rec)
    if (
        str(z["key"]),
        tuple(z["counts"]),
        float(z["energy"]),
        int(z["j"]),
        str(z["code"]),
    ) != (k, config(k, t).counts, 54.4, 6, sha(__file__) + ":" + w.digest()):
        raise ValueError("Wrong single-wave probe")
    if not max(z["defects"]) < 1e-7 or not np.isfinite(z["outgoing"]).all():
        raise ArithmeticError("Flux")
    return z


def run(folder, k, t):
    path = folder / f"{k}-{t}.npz"
    start = time.monotonic()
    if path.exists():
        read(path, k, t)
        return path.name + " already saved"
    cfg = config(k, t)
    a = w.a
    a.generate.initialize(cfg)
    grid, atom, pot = a.generate.GRID, a.generate.TARGET, a.generate.GREEN
    probes = a.packets(grid, atom, 6, pot.ncut)
    raw = a.scattering.partial(
        grid,
        atom,
        54.4,
        6,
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
        j=6,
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
    read(tmp, k, t)
    tmp.replace(path)
    return f"{path.name} {time.monotonic()-start:.1f} s, defect {max(errors):.3g}"


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(solver_workers(int(sys.argv[2]))) as pool:
        for fut in as_completed(
            [pool.submit(run, dest, k, t) for k in "HA" for t in "hg"]
        ):
            print(fut.result(), flush=True)
