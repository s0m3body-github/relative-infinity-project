"""Finite energy splits inside the open interval, including a complete extra p orbital."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from copy import copy
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import coherence_dense as d
from . import coherence_edge as edge
from .data import save, sha
from .g_return import jsonable

cs = d.cs
s = cs.s
tp = s.tp
fm = s.fm
cr = s.cr
rp = cr.rp
RADII = np.array([0.50, 0.90, 0.99, 0.9999, 1.0])
PICK = tp.fs.km.ALL
FULL = (36, "p1", 54.4)


def phase(k, e, scales, radii):
    return np.stack([edge.phases(k, e, v, 1.0, radii) for v in scales])


def block(h, col):
    a = np.zeros((len(col), 3, 2), complex)
    if h not in (1, 2) or col.shape[1] != h:
        raise ValueError("Wrong bound channel")
    a[:, h - 1 : 2 * h - 1, :] = col[..., None]
    return a


def larger(full):
    n, k, e = FULL
    packets, run = d.p.enlarged(full, n, k, e)
    beam = copy(tp.st.law.inv.beam(tp.st.law.donors.INPUT, str(n), 16))
    det = copy(beam.det)
    direct = d.fa.Direct(n, e, packets, beam, run)
    det.base, det.speed = direct.base, direct.speed
    beam.initial = dict(beam.initial, two_p=direct.total[-1])
    v = SimpleNamespace(
        packets=packets,
        d=det,
        beam=beam,
        e=e,
        mapping={j: [] for j in packets},
        integral={j: [] for j in packets},
    )
    for j, key, h, col in direct.modes:
        if h:
            v.mapping[j].append((key, block(h, col)))
    for j, key, old, w in direct.parts:
        v.integral[j].append((key, old[-1], w * d.ds.WEIGHT))
    return v


def select(stage, extra):
    c, j = cs.required(stage)
    if extra:
        c = c + [("p1", 36, i, tp.fs.km.ROWS[i]) for i in PICK]
        j = j + list(range(910, 974))
    return c, j


def response(d, shape, laws, rates, x, w, radii, spin=False):
    p = rp.Profile(d, shape)
    a, _, u = p.inputs(laws, rates)
    k = np.zeros_like(p.b.real)
    eps = np.zeros_like(k)
    for h, t in enumerate(d.packets.values()):
        levels = t["orbitals"][:, 2]
        e = levels[t["labels"][:, 0]]
        eps[h, :, : len(e)] = e
        k[h, :, : len(e)] = float(t["energy"]) / tp.gp.ds.es.HARTREE - (e - levels[0])
    base = phase(k, eps, [0.0, *cr.SCALES.values()], radii)
    size = shape.radius * np.where(rp.ARC[laws], np.pi, 1.0)[:, None, None, None]
    sign = rp.NEGATIVE[laws, None, None, None] * np.pi / 2
    worst = 0.0

    def record(delta, loss):
        nonlocal worst
        err = np.max(abs((abs(p.b + delta) ** 2 + loss).sum(axis=-1) - 1))
        if not err < 1e-8:
            raise ArithmeticError("Unbalanced interior")
        worst = max(worst, err)
        v = cr.tr.detector(
            d, p, delta.reshape(-1, *p.b.shape), loss.reshape(-1, *p.b.shape), spin
        )
        return v.reshape(*delta.shape[:-3], *v.shape[1:])

    total = []
    for off in x:
        phi = base[:, :, :, None] * ((1 + off) * size)
        delta = rp.return_delta(p.b, a, phi + sign, u)
        shared = record(delta, np.zeros_like(delta.real)).mean(axis=2)
        q, t = cr.fresh(np.moveaxis(phi, 2, 0), np.array([0.5, 0.5]))
        same = phi[:, :, 0] == phi[:, :, 1]
        q = np.where(same, 1.0, q)
        t = np.where(same, phi[:, :, 0], t)
        renewed = record(*cr.tr.solve(p.b, a, t + sign, u, q))
        total.append(np.stack((shared, renewed), axis=1))
    v = np.einsum("fx,xskrj...->rskfj...", w, np.stack(total), optimize=True)
    return v.reshape(len(radii), 8, len(w), len(laws), *v.shape[5:]), worst


def initialize(folder, extra, source, beam, full):
    global enlarged
    s.lib.initialize(folder, extra, source, beam)
    enlarged = larger(full)


def calculate(i, laws, rates, radii):
    shape = rp.SHAPES[i]
    x, w = tp.gp.plan(shape)
    w = w[list(s.ts.FAMILIES)]
    use = w.sum(axis=0) > 0
    worst = 0.0

    def get(d, spin=False):
        nonlocal worst
        y, e = response(d, shape, laws, rates, x[use], w[:, use], radii, spin)
        worst = max(worst, e)
        return y

    nom = {k: get(d) for k, d in fm.targets.items()}
    off = {k: get(d) for k, d in fm.offsets.items()}
    test = {k: get(d) for k, d in tp.fresh.items()}
    pairs = np.stack([get(fm.spin.targets[k], True) for k in fm.spin.KEYS], axis=-2)
    v, _, _ = tp.panel(nom, off, test, pairs)
    low = [get(d)[..., pick, :] for d, pick in s.lib.early]
    return np.concatenate([v, *low, get(enlarged)[..., PICK, :]], axis=-2), worst


def run(arg):
    i, laws, sign, out = arg
    path = fm.paths / f"{i:03d}.npz"
    final = out / path.name
    if final.exists():
        return
    with np.load(path, allow_pickle=False) as rec:
        if (
            int(rec["index"]) != i
            or json.loads(str(rec["inputs"])) != fm.spin.reference
        ):
            raise ValueError("Changed fit")
        rates = rec["rate"][laws]
    value, worst = calculate(i, laws, rates, RADII)
    tmp = final.with_suffix(".tmp.npz")
    np.savez(
        tmp, index=i, signature=sign, fit=sha(path), laws=laws, data=value, defect=worst
    )
    tmp.replace(final)


def validate(path, i, laws, source, sign):
    with np.load(path, allow_pickle=False) as rec:
        if (
            int(rec["index"]) != i
            or str(rec["signature"]) != sign
            or str(rec["fit"]) != sha(source / path.name)
            or not np.array_equal(rec["laws"], laws)
        ):
            raise ValueError("Stale interior")
        x = rec["data"]
        if (
            x.shape != (len(RADII), 8, 5, len(laws), 974, 2)
            or not np.isfinite(x).all()
            or x[..., 1].min() <= 0
            or not float(rec["defect"]) < 1.0e-8
        ):
            raise ValueError("Invalid transfer")
        np.testing.assert_allclose(x[:, 0], x[:, 1], rtol=2e-8, atol=2e-9)
        return x, float(rec["defect"])


def study(folder, extra, source, beam, full, score, dense, out, workers, limit):
    out.mkdir(exist_ok=True, parents=True)
    ref = json.loads(score.read_bytes())
    check = json.loads(dense.read_bytes())
    inputs = s.stamp(folder, extra, beam, "pair")
    waves = [sha(d.p.full.path(full, *FULL, j)) for j in range(113)]
    if (
        ref["inputs"] != inputs
        or check["score"] != sha(score)
        or check["fresh"]["36-p1"]["inputs"] != waves
        or check["code"] != sha(d.__file__)
        or ref["code"] != sha(cs.__file__)
    ):
        raise ValueError("Changed reference")
    info = dict(
        code=sha(__file__),
        edge=sha(edge.__file__),
        score=sha(score),
        dense=sha(dense),
        radii=RADII.tolist(),
        inputs=inputs,
        waves=waves,
    )
    sign = s.digest(info)
    jobs = [(i, laws, sign, out) for i, laws, _, _ in s.ts.jobs({}, out)][:limit]
    with ProcessPoolExecutor(
        solver_workers(workers),
        initializer=initialize,
        initargs=(folder, extra, source, beam, full),
    ) as pool:
        for index, _ in enumerate(pool.map(run, jobs), 1):
            print(index, len(jobs), flush=True)
    numbers = []
    parts = []
    worst = 0.0
    digest = hashlib.sha256()
    for i, laws, _, _ in jobs:
        path = out / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        x, err = validate(path, i, laws, source, sign)
        numbers.append(192 * i + laws)
        parts.append(x)
        worst = max(worst, err)
    if limit is not None:
        return
    ids = s.lib.ids(np.concatenate(numbers))
    x = np.concatenate(parts, axis=3).reshape(len(RADII), 8, len(ids), 974, 2)
    del parts
    if len(ids) != 510 or not np.all(np.diff(ids) > 0):
        raise ValueError("Missing launch")
    g = cs.complement([1])
    names = np.concatenate([ids + i * cs.STEP for i in g])
    weights = ref["cases"]["pooled"]["both"]["weights"]
    info.update(
        digest=digest.hexdigest(),
        defect=worst,
        cases={},
        columns=[v[:3] for v in select("both", True)[0]],
    )
    for r, y in reversed(list(zip(RADII, x, strict=True))):
        y = y[g].reshape(-1, 974, 2)
        c, pick = select("both", True)
        v = tp.errors(cs.r.project(y, names, weights)[pick], c)
        if r == 1:
            want = np.r_[
                check["signed"],
                np.array(check["fresh"]["36-p1"]["result"]["signed"])[PICK],
            ]
            np.testing.assert_allclose(v, want[pick], atol=2e-7, rtol=0.0)
            info["replay"] = max(abs(v - want[pick]))
        data = info["cases"][str(r)] = dict(frozen=v)
        for extra_label, add in (("expanded", True), ("original", False)):
            tests = data[extra_label] = {}
            for stage in cs.MODES:
                c, pick = select(stage, add)
                start = cs.pr.seed(c) + [
                    j for j, t in enumerate(c) if t[0] in (16.5, 30)
                ]
                t = tests[stage] = cs.pr.price(y[:, pick], c, names, start)
                if "weights" in t:
                    all_c, ix = select("both", True)
                    t["transfer"] = tp.errors(
                        cs.r.project(y, names, t["weights"])[ix], all_c
                    )
                print(
                    r,
                    extra_label,
                    stage,
                    t.get("maximum"),
                    len(t.get("weights", [])),
                    flush=True,
                )
                save(out / "interior.json", jsonable(info))
                if "maximum" in t:
                    break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "full", "score", "dense", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("workers", type=int)
    p.add_argument("--limit", type=int)
    study(**vars(p.parse_args()))
