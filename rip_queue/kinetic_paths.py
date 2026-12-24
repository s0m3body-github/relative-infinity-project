"""Finite two-arm collision with projected outgoing kinetic energies in atomic units."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from . import dual_bounds as db
from .data import sha
from .g_return import jsonable

dt = db.dt
ds = dt.ds
C = ds.es.C
NAMES = (
    "ground",
    "second",
    "ground-second",
    "second-ground",
    "second-third",
    "third-second",
    "mean-energy",
    "mean-momentum",
)
GEOM, KIND, SIGN = np.unravel_index(ds.LOOP, (2, 8, 2))
LENGTH = np.where(GEOM, np.pi, 1.0)
JUNCTION = ds.dl.junction(ds.ANGLES[ds.MIX], 1 - 2 * SIGN)
OFF = ds.dl.junction(np.zeros_like(ds.MIX), 1 - 2 * SIGN)


def momentum(k):
    k = np.asarray(k)
    if np.any(k < 0) or not np.isfinite(k).all():
        raise ValueError("A closed exit cannot carry an outgoing wave")
    return np.sqrt(k * (2 + k / C**2))


def velocity(k):
    return momentum(k) / (1 + k / C**2)


def components(w, v):
    """Eight pairs of wave numbers for each spin. No division by exit velocity."""
    e = float(w["energy"]) / ds.es.HARTREE
    a, b = e - 3 / 8, e - 4 / 9
    fixed = momentum([[e, e], [a, a], [e, a], [a, e], [a, b], [b, a]])
    energies = w["orbitals"][:, 2]
    k = e - (energies[w["labels"][:, 0]] - energies[0])
    p = momentum(k)
    weight = abs(v) ** 2
    norm = weight.sum(axis=1)
    if not np.all((norm == 0) | (abs(norm - 1) < 1e-9)):
        raise ArithmeticError("Invalid mode weights")
    weight = weight / np.where(norm == 0, 1, norm)[:, None, :]
    # A missing mode is a closed near end. Give its internal arm the ground phase.
    mean = np.einsum("sci,c->si", weight, k)
    wave = np.einsum("sci,c->si", weight, p)
    q = np.empty((8, 2, 2))
    q[:6] = fixed[:, None, :]
    q[6] = momentum(np.where(norm == 0, e, mean))
    q[7] = np.where(norm == 0, momentum(e), wave)
    return q


def phases(pair, packets, modes, ids):
    q = np.stack([components(w, modes[j]) for j, w in packets.items()], axis=1)
    radii = np.array([p.radius for p in pair])
    return LENGTH[ids, None, None, None] * q[KIND[ids]] * radii


def roundtrip(phi, m):
    d = np.exp(1j * phi)
    return d[..., None] * m[:, None, None] * d[..., None, :]


class Profile(ds.Profile):
    def __init__(self, detector, pair):
        super().__init__(detector, pair)
        self.phi = phases(pair, detector.packets, self.modes, ds.IDS)
        self.z = roundtrip(self.phi, JUNCTION)
        self.disconnected = roundtrip(self.phi, OFF)
        self.m = JUNCTION

    def change(self, ids, rate, mode="on"):
        if mode == "erase":
            return super().change(ids, rate, mode)
        if mode not in ("on", "off"):
            raise ValueError(mode)
        z = self.z if mode == "on" else self.disconnected
        mat = ds.dl.response(self.prompt(ids, rate), z[ids])
        delta = (mat @ self.x[..., None])[..., 0] - self.x
        defect = np.max(abs((abs(self.x + delta) ** 2 - abs(self.x) ** 2).sum(axis=-1)))
        if not defect < 1e-8:
            raise ArithmeticError("Unbalanced dispersive junction")
        self.max_defect = max(self.max_defect, defect)
        return delta, None


class Panel(db.Panel):
    """The two phase factors now depend on J and spin inside the interval."""

    def enclose(self, ids, lo, hi):
        p = self.p
        g = p.g * ds.MASK[ids, None, :, None]
        (f, u), (b, v), (c, w) = db.disks(
            db.factors(hi, g), db.factors(lo, g), p.z[ids]
        )
        x, y = np.moveaxis(p.x, -1, 0)
        delta = np.stack(((f - 1) * x + c * y, (b - 1) * y + c * x), axis=-1)
        rad = np.stack((u * abs(x) + w * abs(y), v * abs(y) + w * abs(x)), axis=-1)

        def apply(z, mat):
            a = np.stack(
                [z[:, :, s, :].reshape(len(ids), -1) @ mat[s] for s in (0, 1)], axis=-1
            )
            return a.reshape(len(ids), *self.base.shape)

        a = abs(self.base + apply(delta, self.maps))
        err = apply(rad, self.absmap) + db.EPS

        def yields(v):
            s, p0, p1 = np.moveaxis((v**2 @ ds.WEIGHT) * self.w, 2, 0)
            return s, p0, p0 + 2 * p1

        s0, z0, p0 = yields(np.maximum(a - err, 0))
        s1, z1, p1 = yields(a + err)

        def select(s, z, p, other, empty):
            def ratio(x, y):
                return np.divide(x, y, out=np.full_like(x, empty), where=y > 0)

            t = np.stack((s, p, s + p, ratio(z, other), ratio(s, other)), axis=-1)
            return np.column_stack(
                (
                    t[:, self.ix[0], self.ix[1]],
                    ratio(p[:, self.forward], other[:, self.side]),
                )
            )

        return select(s0, z0, p0, p1, 0.0), select(s1, z1, p1, p0, np.inf)


def stamp(folder, extra):
    d = dt.stamp(folder, extra)
    for name in (__file__, db.__file__):
        d[Path(name).name] = sha(name)
    return d


def init(folder, extra, mode):
    global model, job
    job = mode
    model = dt.Survey(folder, extra, free=(mode == "bounds"))


def run(i):
    pair = ds.dl.PAIRS[i]
    if job == "bounds":
        return {
            "limits": json.dumps(
                jsonable(
                    [
                        Panel(Profile(model.beams[n, 54.4], pair)).check()
                        for n in (34, 36)
                    ]
                ),
                allow_nan=False,
            )
        }
    p = Profile(model.beams[34, 100], pair)
    rms, rate = ds.fit(p, model.rows["100"])
    defect = p.max_defect
    trained = np.empty((3, len(ds.IDS), 2, 17))
    for (n, e), d in model.beams.items():
        t = p if d is p.detector else Profile(d, pair)
        for k, mode in enumerate(dt.MODES):
            y = t.predict(ds.IDS, rate, mode)
            a = dt.metrics(model.rows, e, y)
            j = int(n == 36)
            if e == 54.4:
                trained[k, :, j, :14] = a
            else:
                trained[k, :, j, {100: 14, 50: 15, 54: 16}[e]] = a
        defect = max(defect, t.max_defect)
    if not np.isfinite(trained).all() or not np.isfinite(rms).all():
        raise ArithmeticError("Invalid scores")
    return dict(rms=rms, rate=rate, trained=trained, defect=defect)


def study(folder, extra, output, mode, workers, shards):
    inputs = stamp(folder, extra)
    if len(set(shards)) != len(shards) or not set(shards) <= set(range(15)):
        raise ValueError("Invalid partition")
    output.mkdir(exist_ok=True, parents=True)
    pending = []
    for i in range(len(ds.dl.PAIRS)):
        if i % 15 not in shards:
            continue
        path = output / f"{mode}-{i:03d}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as rec:
                if json.loads(str(rec["inputs"])) != inputs or int(rec["index"]) != i:
                    raise ValueError(f"Stale {path}")
        else:
            pending.append(i)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(folder, extra, mode)
    ) as pool:
        for j, (i, result) in enumerate(
            zip(pending, pool.map(run, pending), strict=True), 1
        ):
            path = output / f"{mode}-{i:03d}.npz"
            temp = path.with_suffix(".tmp.npz")
            np.savez_compressed(temp, index=i, inputs=json.dumps(inputs), **result)
            temp.replace(path)
            if j % 15 == 0:
                print(mode, j, len(pending), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "extra", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("mode", choices=("fit", "bounds"))
    parser.add_argument("workers", type=int)
    parser.add_argument("shards", type=int, nargs="+")
    study(**vars(parser.parse_args()))
