"""One set of orbital controls re-evaluated in all nine timing reductions."""

from functools import lru_cache
import numpy as np
from rip_queue.progress import report
from . import tracks as t, beam, epochs, tied, archive
from .beam import e

STEPS = 129
BRANCHES = ("moving", "fixed_sky", "frozen")
PM = np.array([-4.46, -2.8])
ERR = np.array([0.04, 0.6])


def grid(k, steps):
    p = e.grid(k, steps)
    return {
        key: v[-9 * steps - 1 :] if isinstance(v, np.ndarray) else v
        for key, v in p.items()
    }


@lru_cache(maxsize=32)
def galaxy(d):
    variant = 0
    if isinstance(d, tuple):
        d, variant = d
    if variant not in (0, 3, 4):
        raise ValueError("unknown Galactic correction")
    table = e.records.table("galaxy.csv")
    if isinstance(d, str):
        d = e.records.sightline()["markers"][d]["kpc"]
        row = tuple(np.interp(d, np.arange(len(table))/20, col) for col in zip(*table))
    else:
        row = table[round(d * 20)]
    if abs(row[0] - d) > 1e-8:
        raise ValueError("outside Galactic grid")
    g = e.records.kinematic(row, variant, (0, 0))
    return g, e.records.kinematic(row, variant, (1, 0)) - g


def external(u, d):
    g, f = galaxy(d)
    return g + f * np.sum((PM + ERR * u[:, :2]) ** 2, axis=1)


def model(p, name, I, u, d, moving):
    delta = u @ t.TRANSFORM
    changed = dict(
        p,
        x=p["x"] + delta[:, 2] * 1e-6,
        ecc=p["ecc"] + delta[:, 3] * 1e-6,
        period=p["period"] + delta[:, 4] * 1e-12 * beam.DAY,
        advance=p["advance"] + delta[:, 7] * 1e-6,
    )
    q = e.solve(changed, name, I)
    q.update(
        projected=changed["x"], eccentricity=changed["ecc"], period=changed["period"]
    )
    ext = external(u, d)
    v = t.inputs(q, ext)
    v[:, :8] += delta
    if not moving:
        v[:, 13:-1] = 0
    return q, q["decay"] + ext, v


@lru_cache(maxsize=12)
def operator(d, free_sky):
    # First variation at the published timing control. The proposal is
    # checked by recalculating the physical orbit and time record.
    r = t.load()["main"]
    shifts = np.zeros((8, len(r)))
    shifts[:, :8] = t.TRANSFORM
    # Propagate the change in transverse drift through period and phase.
    dr = 2 * PM * ERR * galaxy(d)[1]
    deriv = (t.origin(-5281.0) - t.origin(-5283.0)) / 2
    shifts[:2, :8] += dr[:, None] * deriv
    shifts[:2, 12] = dr
    if not free_sky:
        shifts[:2] = 0
    response = shifts @ r.T
    return -r.T @ response.T @ np.linalg.inv(response @ response.T + np.eye(8))


def trial(p, name, I, d, branch, steps, base=None):
    if branch not in BRANCHES:
        raise ValueError(branch)
    moving = branch != "frozen"
    if base is None:
        base = model(p, name, I, np.zeros((len(p["x"]), 8)), d, True)[2]
    initial = base.copy()
    if not moving:
        initial[:, 13:-1] = 0
    proposal = initial @ operator(d, branch != "fixed_sky")
    u = np.clip(proposal, -2, 2)
    q, rate, v = model(p, name, I, u, d, moving)
    new = tied.later(q) & (abs(rate + 5282) <= 4)
    if np.max(abs(u)) > 2:
        raise ValueError("calibration")
    scores = {k: t.stat(v, r) for k, r in t.load().items()}
    biggest = np.max(list(scores.values()), axis=0)
    main = scores["main"]
    old = archive.early(q)
    printed = (
        np.stack((q["gamma"], q["zeta"], q["h3"], rate), axis=1)
        + old[:, None] * archive.PROFILES["main"]["bias"]
    )
    old_z = (printed - [3587.2, 0.905, 5.10, -5294]) / [1.5, 0.009, 0.18, 5]
    historical = np.max(abs(old_z), axis=1) <= 2
    live = new & (main <= tied.LIMIT)
    robust = live & (biggest <= tied.LIMIT)

    def record(j):
        return dict(
            later=bool(new[j]),
            linked=float(main[j]),
            worst=float(biggest[j]),
            u=u[j].tolist(),
            endpoints=bool(np.max(abs(proposal[j])) > 2),
            old_z=old_z[j].tolist(),
            apparent=float(rate[j]),
            scores={k: float(w[j]) for k, w in scores.items()},
            **{
                k: float(q[k][j])
                for k in (
                    "zeta",
                    "delta",
                    "phase",
                    "a",
                    "b",
                    "gamma",
                    "observed",
                    "h3",
                    "decay",
                    "i38",
                    "spin",
                )
            },
        )

    def best(s):
        return record(int(np.argmin(np.where(new, s, np.inf)))) if new.any() else None

    tests = dict(
        later=new,
        main=live,
        within5=new & (main <= tied.LIMIT5),
        robust=robust,
        original=robust & historical,
        interior=robust & (np.max(abs(u), axis=1) < 2),
        earlier_shape=robust & (abs(q["zeta"] - 0.905) < 1e-10),
        later_shape=robust & (abs(q["zeta"] - 0.911) < 1e-10),
    )
    return dict(
        counts={k: int(sum(v[:-1])) for k, v in tests.items()},
        cuts={k: int(sum((live & (z > tied.LIMIT))[:-1])) for k, z in scores.items()},
        central=record(-1),
        prior=record(-1 - steps + (steps - 1) // 4),
        best=best(main),
        robust=best(biggest),
    )


def packet(law, shape, radius, size=32768, steps=STEPS):
    I, error = epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in e.ANGLES:
        p = grid(k, steps)
        for name in e.MODELS:
            choices = {}
            for d in tied.DISTANCES:
                base = model(p, name, I, np.zeros((len(p["x"]), 8)), d, True)[2]
                choices[str(d)] = {
                    b: trial(p, name, I, d, b, steps, base) for b in BRANCHES
                }
            models[f"{name}/{k}"] = choices
            report(9 + len(models), 29, "orbital calibration and pulse fits")
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets):
    cells = beam.collect(packets, "refit", STEPS)

    def summarize(rows):
        out = tied.aggregate(rows)
        out["cuts"] = {k: sum(r["cuts"][k] for r in rows) for k in rows[0]["cuts"]}
        out["prior"] = {
            k: sum(bool(r[k]["later"] and r[k]["worst"] <= tied.LIMIT) for r in rows)
            for k in ("prior", "central")
        }
        return out

    return dict(
        models={
            k: {
                str(d): {
                    b: summarize([r[k][str(d)][b] for r in cells]) for b in BRANCHES
                }
                for d in tied.DISTANCES
            }
            for k in epochs.KEYS
        }
    )


if __name__ == "__main__":
    beam.dispatch("refit", packet, reduce)
