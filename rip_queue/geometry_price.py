"""Test nonnegative distributions over all path responses on both hydrogen targets."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import geometry_joint as gj
from . import flight_trials as ft
from .data import save, sha
from .g_return import jsonable

gp = gj.gp
STRIDE = len(gp.rp.SHAPES) * len(gp.rp.LAWS)


def columns():
    rows = gp.ds.rows()
    return [(*t, rows["54" if t[0] == 54 else "54.4"][t[2]]) for t in gj.labels()]


def seed(cols):
    initial = set(gp.labels())
    return [j for j, t in enumerate(cols) if t[:3] in initial]


def price(x, cols, ids, start):
    """Stop only on a dual bound or after checking the omitted rows on the primal."""
    select = list(start)
    rounds = []
    for _ in range(len(cols) + 1):
        t = ft.decide(x[:, select], [cols[i] for i in select], ids)
        rec = dict(rows=len(select))
        rounds.append(rec)
        t.update(rounds=rounds, size=len(ids), conditions=len(cols))
        if "maximum" in t:
            return t
        pos = np.searchsorted(ids, [i for i, w in t["weights"]])
        np.testing.assert_array_equal(ids[pos], [i for i, w in t["weights"]])
        y = np.einsum("i,ijk->jk", [w for i, w in t["weights"]], x[pos])
        pred = y[:, 0] / y[:, 1]
        z = gp.ds.et.signed([r[-1] for r in cols], pred)
        failures = [k for k in np.argsort(-abs(z)) if abs(z[k]) > 1.0]
        rec.update(components=len(pos), misses=len(failures), worst=max(abs(z)))
        if not failures:
            t.update(full_signed=z, full_prediction=pred, full_counts=y)
            return t
        add = failures[:10]
        if set(add).intersection(select):
            raise ArithmeticError("Active constraints were lost")
        rec["add"] = [cols[k][:3] for k in add]
        select.extend(add)
    raise ArithmeticError("Incomplete panel")


def load(folder, nodes, source, extra):
    inputs = gj.stamp(folder, extra)
    parts = []
    ids = []
    digest = hashlib.sha256()
    worst = 0.0
    for i in range(len(gp.rp.SHAPES)):
        path = nodes / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        with np.load(path, allow_pickle=False) as rec:
            if (
                int(rec["index"]) != i
                or str(rec["fit"]) != sha(source / path.name)
                or json.loads(str(rec["inputs"])) != inputs
            ):
                raise ValueError(f"Stale detector output at {path}")
            laws = rec["ids"]
            if not len(laws):
                continue
            x = rec["counts"]
            if (
                x.shape != (len(gp.FAMILIES), len(laws), 406, 2)
                or not np.isfinite(x).all()
                or x[..., 1].min() <= 0
                or not float(rec["defect"]) < 1e-8
            ):
                raise ValueError(f"Invalid columns at {path}")
            ids.append(i * len(gp.rp.LAWS) + laws)
            parts.append(x)
            worst = max(worst, float(rec["defect"]))
    ids = np.concatenate(ids)
    ids = np.concatenate([ids + j * STRIDE for j in range(len(gp.FAMILIES))])
    if not np.all(np.diff(ids) > 0) or len(ids) != 398268:
        raise ArithmeticError("Unexpected event pool")
    x = np.concatenate(parts, axis=1).reshape(len(ids), 406, 2)
    return dict(inputs=inputs, digest=digest.hexdigest(), defect=worst), ids, x


def study(folder, nodes, source, extra, screen, out):
    info, ids, x = load(folder, nodes, source, extra)
    cols = columns()
    use = seed(cols)
    info.update(
        code=sha(__file__),
        pricing=sha(ft.__file__),
        screen=sha(screen),
        columns=[t[:3] for t in cols],
        replay={},
        cases={},
    )
    # Replay every earlier fit directly on new detector counts in the original order.
    lookup = [info["columns"].index(t) for t in gp.labels()]
    for key, t in json.loads(screen.read_bytes())["cases"].items():
        if "weights" not in t:
            continue
        ix, w = zip(*t["weights"])
        p = np.searchsorted(ids, ix)
        np.testing.assert_array_equal(ids[p], ix)
        y = np.einsum("i,ijk->jk", w, x[p])
        z = gp.ds.et.signed([r[-1] for r in cols], y[:, 0] / y[:, 1])
        np.testing.assert_allclose(z[lookup], t["signed"], atol=5e-8, rtol=0.0)
        info["replay"][key] = dict(
            passes=sum(abs(z) <= 1),
            worst=max(abs(z)),
            change=max(abs(z[lookup] - t["signed"])),
        )
    for title, mask in [
        ("pooled", slice(None)),
        ("boundary", slice(np.searchsorted(ids, 2 * STRIDE), None)),
        ("separate", (gp.rp.RESOLVED[ids % len(gp.rp.LAWS)] | (ids % STRIDE == 0))),
    ]:
        t = price(x[mask], cols, ids[mask], use)
        info["cases"][title] = t
        print(
            title,
            t["size"],
            t.get("maximum"),
            len(t.get("weights", [])),
            len(t["rounds"]),
            flush=True,
        )
        save(out, jsonable(info))
        if title == "pooled" and "maximum" in t:
            break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "nodes", "source", "extra", "screen", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
