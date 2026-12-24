"""Frozen profiles, then independent refits to the reduced conflict and the full panel."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import geometry_profile as g
from . import flight_trials as ft
from .data import save, sha
from .g_return import jsonable

gp = g.gp
fs = ft.fs
ds = gp.ds


def prior():
    return json.loads(gp.ROOT.read_bytes())["coherent"]["all"]["details"]


def columns():
    return [
        (e, n, j, fs.ROWS["54"][j] if e == 54 else fs.km.ROWS[j])
        for e, n, j in gp.labels()
    ]


def extract(a, c):
    out = []
    lookup = {t[:3]: k for k, t in enumerate(fs.labels())}
    for e, n, j in gp.labels():
        if e == 54:
            z = c[..., lookup[e, n, j]]
            out.append(np.stack((z, np.ones_like(z)), axis=-1))
        else:
            out.append(a[..., fs.W.index(e), fs.BOTH.index(n), j, :])
    return np.stack(out, axis=-2)


def error(x):
    return ds.et.signed([t[-1] for t in columns()], x[..., 0] / x[..., 1])


def trials(x, ids):
    err = error(x)
    best = np.argmin(abs(err).max(axis=-1))
    score = (abs(err) <= 1).sum(axis=-1)
    t = ft.decide(x, columns(), ids)
    t.update(
        size=len(ids),
        best=score.max(),
        single_passes=sum(score == 35),
        nearest_single=ids[best],
        nearest_signed=err[best],
    )
    return t


def load(nodes, source, extra, old):
    parts = []
    inputs = gp.fm.rb.stamp(ds.sw.LOCAL, extra)
    inputs.update({p.name: sha(p) for p in (Path(gp.__file__), gp.ROOT)})
    digest = hashlib.sha256()
    worst = 0.0
    replay = 0.0
    for i, shape in enumerate(gp.rp.SHAPES):
        path = nodes / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        with np.load(path, allow_pickle=False) as rec, np.load(
            old / path.name, allow_pickle=False
        ) as ref:
            if (
                json.loads(str(rec["inputs"])) != inputs
                or int(rec["index"]) != i
                or str(rec["fit"]) != sha(source / path.name)
                or str(ref["fit"]) != str(rec["fit"])
            ):
                raise ValueError(f"Bad source {path}")
            laws = rec["ids"]
            np.testing.assert_array_equal(laws, ref["ids"])
            if not len(laws):
                continue
            x, w = gp.plan(shape)
            np.testing.assert_allclose(x, rec["x"], atol=2e-14, rtol=0.0)
            np.testing.assert_allclose(w, rec["w"], atol=2e-14, rtol=0.0)
            z = rec["counts"]
            if (
                z.shape != (len(gp.FAMILIES), len(laws), 35, 2)
                or not np.isfinite(z).all()
                or np.min(z[..., 1]) <= 0
                or not float(rec["defect"]) < 1e-8
            ):
                raise ValueError(f"Invalid calculation {path}")
            worst = max(worst, float(rec["defect"]))
            orig = extract(ref["angular"][[0, 7]], ref["other"][[0, 7]])
            replay = max(replay, abs(z[:2] - orig).max())
            np.testing.assert_allclose(z[:2], orig, rtol=0.0, atol=2e-8)
            parts.append((i * 192 + laws, z))
    ids = np.concatenate([k for k, v in parts])
    counts = np.concatenate([v for k, v in parts], axis=1)
    return (
        dict(
            code=sha(__file__),
            inputs=inputs,
            digest=digest.hexdigest(),
            defect=worst,
            replay=replay,
            size=len(ids),
        ),
        ids,
        counts,
    )


def study(nodes, source, extra, old, out):
    info, ids, counts = load(nodes, source, extra, old)
    info.update(frozen={}, cases={})
    loc = np.searchsorted(ids, list(g.frozen()))
    np.testing.assert_array_equal(ids[loc], list(g.frozen()))
    pool = np.einsum("i,fijk->fjk", list(g.frozen().values()), counts[:, loc])
    for j, key in enumerate(gp.FAMILIES):
        y = pool[j]
        err = error(y)
        info["frozen"][key] = dict(counts=y, signed=err, passes=sum(abs(err) <= 1))
    base = prior()
    orig = extract(np.array(base["counts"]), np.array(base["other"]))
    info["prior"] = dict(
        counts=orig, signed=error(orig), passes=sum(abs(error(orig)) <= 1)
    )
    for name, pick in [
        ("separate", gp.rp.RESOLVED[ids % 192] | (ids == 0)),
        ("all", ids >= 0),
    ]:
        for j, key in enumerate(gp.FAMILIES):
            t = trials(counts[j, pick], ids[pick])
            info["cases"][name + "-" + key] = t
            print(
                name,
                key,
                t["best"],
                len(t.get("weights", [])),
                t.get("maximum"),
                flush=True,
            )
        for tag, group in [("boundary", range(2, 13)), ("pooled", range(13))]:
            x = np.concatenate([counts[j, pick] for j in group])
            keys = np.concatenate([ids[pick] + j * g.STRIDE for j in group])
            t = trials(x, keys)
            info["cases"][name + "-" + tag] = t
            print(
                name,
                tag,
                t["best"],
                len(t.get("weights", [])),
                t.get("maximum"),
                flush=True,
            )
    save(out, jsonable(info))


def continuous(folder, source, extra, out):
    result = dict(code=sha(__file__), inputs=g.stamp(ds.sw.LOCAL, extra), cases={})
    old = json.loads((gp.ROOT.parent / "hydrogen-flight-confirm.json").read_bytes())[
        "results"
    ]["fixed"]
    mix = g.frozen()
    for order in g.ORDERS:
        values = []
        worst = 0.0
        digest = hashlib.sha256()
        for i in mix:
            path = folder / f"{order}-{i}.npz"
            digest.update(sha(path).encode())
            with np.load(path, allow_pickle=False) as rec:
                if (
                    int(rec["index"]) != i
                    or int(rec["order"]) != order
                    or json.loads(str(rec["inputs"])) != result["inputs"]
                    or str(rec["fit"]) != sha(source / f"{i//192:03d}.npz")
                ):
                    raise ValueError(f"Bad source {path}")
                if not float(rec["defect"]) < 1e-8:
                    raise ValueError("Flux imbalance")
                worst = max(worst, float(rec["defect"]))
                values.append([rec[k] for k in ("angular", "other", "pairs")])
        panels = [np.stack(v, axis=1) for v in zip(*values, strict=True)]
        merged = [np.einsum("i,fi...->f...", list(mix.values()), v) for v in panels]
        for k, z in zip(("counts", "other", "spin_pairs"), merged, strict=True):
            np.testing.assert_allclose(z[-1], old[k], atol=2e-9, rtol=0.0)
        rows = {}
        for j, key in enumerate(g.FAMILIES):
            r = fs.report(*(v[j] for v in merged))
            r["subset"] = error(extract(merged[0][j], merged[1][j]))
            rows[key] = r
            print(
                order,
                key,
                r["priority"].tolist()[:3],
                r["controls"],
                r["spin_passes"],
                sum(abs(r["subset"]) <= 1),
                flush=True,
            )
        result["cases"][str(order)] = dict(
            families=rows, defect=worst, digest=digest.hexdigest()
        )
    result["trials"] = {}
    for j, key in enumerate(g.FAMILIES):
        data = [v[j] for v in panels]
        for tag, width in [("center", 1), ("ten", 2), ("medium", 3)]:
            x, labels = ft.panel(*data, fs.km.ALL, width, small=True)
            result["trials"][key + "-" + tag] = ft.decide(
                x, labels, np.array(list(mix))
            )
        result["trials"][key + "-subset"] = trials(
            extract(*data[:2]), np.array(list(mix))
        )
    save(out, jsonable(result))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("screen", "continuous"))
    for k in ("folder", "source", "extra", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--old", type=Path)
    args = p.parse_args()
    if args.mode == "screen":
        study(args.folder, args.source, args.extra, args.old, args.out)
    else:
        continuous(args.folder, args.source, args.extra, args.out)
