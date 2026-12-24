"""Refine J=13 on both atoms and reserve new energies for prediction only."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from copy import copy
import json
from pathlib import Path
import numpy as np
from . import transit_hybrid as h
from . import transit_score as sc
from .data import save, sha
from .g_return import jsonable

tp = sc.tp
ts = sc.ts
J = h.J
NEW = 54.3945
ALL = tp.fs.km.ALL


def tests():
    return [(n, k, e) for k in ("p1", "p2") for n in (36, 34) for e in h.tb.ENERGIES]


def refined(d, new):
    """Change the bare reference for both the angles and the integrated 2p flux."""
    old = d.packets[J]
    move = dict(h.mapping(old, new))
    b = copy(d)
    b.packets = {**d.packets, J: new}
    b.beam = copy(d.beam)
    b.beam.initial = dict(d.beam.initial)
    b.d = copy(d.d)
    b.d.base = d.d.base.copy()
    b.mapping = {**d.mapping, J: []}
    b.integral = {**d.integral, J: []}

    def delta(k):
        return new["start"][:, move[k]] - old["start"][:, k]

    for k, m in d.mapping[J]:
        b.mapping[J].append((move[k], m))
        b.d.base[:, 1:] += m * delta(k)
    for k, base, w in d.integral[J]:
        value = base + delta(k)
        b.integral[J].append((move[k], value, w))
        b.beam.initial["two_p"] += w @ (abs(value) ** 2 - abs(base) ** 2)
    return b


def load(beam, refine, n, key, e):
    if key == "base":
        hashes = {str(j): sha(h.gd.expected(beam, n, e, j)) for j in range(113)}
        return tp.st.Offset(beam, n, e), hashes
    path = h.tb.path(refine, n, key, e, J)
    with np.load(path, allow_pickle=False) as rec:
        z = dict(rec)
    if (
        str(z["code"]) != sha(h.tb.__file__)
        or str(z["approach"]) != sha(h.tb.approach.__file__)
        or tuple(z["counts"]) != h.tb.config(n, key).counts
        or (int(z["n"]), int(z["j"]), float(z["energy"])) != (n, J, e)
        or not float(z["defect"]) < 1e-7
    ):
        raise ValueError("Invalid replacement")
    return refined(tp.st.Offset(beam, n, e), z), sha(path)


def extra(d, source, keys):
    parts = []
    worst = 0.0
    for i, laws, _, _ in ts.jobs({}, source):
        shape = tp.rp.SHAPES[i]
        x, w = tp.gp.plan(shape)
        w = w[list(ts.FAMILIES)]
        use = w.sum(axis=0) > 0
        with np.load(source / f"{i:03d}.npz", allow_pickle=False) as rec:
            rates = rec["rate"][laws]
        y, err = tp.tr.evaluate(d, shape, laws, rates, x[use], keys)
        worst = max(worst, err)
        parts.append(np.einsum("fx,klxij->kflij", w[:, use], y, optimize=True))
    a = np.concatenate(parts, axis=2).reshape(len(keys), -1, 106, 2)
    if a.shape[1] != 510 or not np.isfinite(a).all() or a[..., 1].min() <= 0:
        raise ArithmeticError("Invalid detector")
    return a, worst


def project(x, ids, weights):
    ix, w = zip(*weights)
    p = np.searchsorted(ids, ix)
    np.testing.assert_array_equal(ids[p], ix)
    return np.einsum("i,ijk->jk", w, x[p])


def read(x, ids, weights):
    y = project(x, ids, weights)
    pred = y[:, 0] / y[:, 1]
    z = tp.gp.ds.et.signed(tp.fs.km.ROWS, pred)
    return dict(
        prediction=pred,
        signed=z,
        passes=sum(abs(z[ALL]) <= 1),
        misses=[j for j in ALL if abs(z[j]) > 1],
    )


def study(folder, extra_dir, source, beam, refine, nodes, score, hybrid, out, points):
    info, ids, x = sc.load(folder, extra_dir, source, beam, nodes)
    prior = json.loads(score.read_bytes())
    frozen = json.loads(hybrid.read_bytes())["tests"]
    if info["digest"] != prior["digest"] or sha(sc.__file__) != prior["code"]:
        raise ValueError("Stale sweep")
    keys = [key for key, v in prior["cases"].items() if "weights" in v.get("both", {})]
    info.update(
        code=sha(__file__),
        score=sha(score),
        hybrid=sha(hybrid),
        cases={},
        tests={},
        replay=0.0,
    )
    cols = tp.columns()
    parts = [x[[ts.RULES.index(k) for k in keys]]]
    for n, key, e in tests():
        label = f"{n}-{key}-{e}"
        d, src = load(beam, refine, n, key, e)
        y, err = extra(d, source, keys)
        diff = max(
            abs(
                read(y[0], ids, tp.components())["signed"]
                - frozen[f"{n}-{key}"][str(e)]["readout"]["signed"]
            )
        )
        if diff > 2e-8:
            raise ArithmeticError("Independent detector mismatch")
        info["replay"] = max(info["replay"], diff)
        info["tests"][label] = dict(source=src, defect=err)
        cols.extend((f"{key}-{e}", n, j, tp.fs.km.ROWS[j]) for j in ALL)
        parts.append(y[:, :, ALL])
        print(label, diff, flush=True)
    data = np.concatenate(parts, axis=2)
    info.update(columns=[t[:3] for t in cols])
    for ix, key in enumerate(keys):
        w = prior["cases"][key]["both"]["weights"]
        z = tp.errors(project(data[ix], ids, w), cols)
        np.testing.assert_allclose(
            z[:826], prior["cases"][key]["both"]["full_signed"], rtol=0.0, atol=2e-8
        )
        v = sc.pr.price(data[ix], cols, ids, sc.pr.seed(cols))
        info["cases"][key] = dict(
            fixed=z, passes=(abs(z[826:].reshape(-1, 64)) <= 1).sum(axis=1), refit=v
        )
        print(
            key,
            info["cases"][key]["passes"],
            v.get("maximum"),
            len(v.get("weights", [])),
            flush=True,
        )
    info["holdout"] = {}
    for point in points:
        nn, ee = point.split("-")
        n, e = int(nn), float(ee)
        if (
            e not in h.gd.gb.ENERGIES[2:]
            or n not in (34, 36)
            or point in info["holdout"]
        ):
            raise ValueError("Need a new beam")
        d, src = load(beam, refine, n, "base", e)
        y, err = extra(d, source, keys)
        a = info["holdout"][point] = dict(
            source=src, defect=err, original=read(y[0], ids, tp.components()), cases={}
        )
        for ix, key in enumerate(keys):
            v = info["cases"][key]["refit"]
            t = a["cases"][key] = dict(
                fixed=read(y[ix], ids, prior["cases"][key]["both"]["weights"])
            )
            if "weights" in v:
                t["robust"] = read(y[ix], ids, v["weights"])
            print(
                point,
                key,
                [
                    (k, u["passes"], round(u["prediction"][68], 5), u["misses"])
                    for k, u in t.items()
                ],
                flush=True,
            )
    save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in (
        "folder",
        "extra_dir",
        "source",
        "beam",
        "refine",
        "nodes",
        "score",
        "hybrid",
        "out",
    ):
        p.add_argument(k, type=Path)
    p.add_argument("points", nargs="*")
    study(**vars(p.parse_args()))
