"""Common-law feasibility after restoring all controls at each beam setting."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import transit_sweep as ts
from .data import save, sha
from .g_return import jsonable

tp = ts.tp
pr = tp.ga.pr
MODES = ("nominal", "ten", "all", "fresh", "both")


def indices(cols, key):
    if key in MODES[:3]:
        return tp.ga.use(cols[:570], key)
    if key not in MODES:
        raise ValueError(key)
    return list(range(698 if key == "fresh" else 826))


def load(folder, extra, source, beam, nodes):
    inputs = ts.stamp(folder, extra, beam)
    parts = []
    ids = []
    digest = hashlib.sha256()
    defect = 0.0
    for i, laws, _, _ in ts.jobs(inputs, nodes):
        path = nodes / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        with np.load(path, allow_pickle=False) as rec:
            if (
                int(rec["index"]) != i
                or str(rec["fit"]) != sha(source / path.name)
                or json.loads(str(rec["inputs"])) != inputs
                or not np.array_equal(rec["laws"], laws)
            ):
                raise ValueError(f"Stale result {i}")
            v = rec["data"]
            if (
                v.shape != (len(ts.RULES), len(ts.FAMILIES), len(laws), 826, 2)
                or not np.isfinite(v).all()
                or v[..., 1].min() <= 0
                or not float(rec["defect"]) < 1e-8
            ):
                raise ArithmeticError("Invalid sector")
            parts.append(v)
            ids.append(192 * i + laws)
            defect = max(defect, float(rec["defect"]))
    ids = np.concatenate(ids)
    np.testing.assert_array_equal(ids, ts.bank(True))
    ids = np.concatenate([ids + j * tp.STRIDE for j in ts.FAMILIES])
    x = np.concatenate(parts, axis=2).reshape(len(ts.RULES), len(ids), 826, 2)
    return (
        dict(
            code=sha(__file__), inputs=inputs, digest=digest.hexdigest(), defect=defect
        ),
        ids,
        x,
    )


def trial(x, ids, cols, key):
    pick = indices(cols, key)
    selected = [cols[j] for j in pick]
    t = pr.price(x[:, pick], selected, ids, pr.seed(selected))
    if "weights" in t:
        ix, w = zip(*t["weights"])
        p = np.searchsorted(ids, ix)
        np.testing.assert_array_equal(ids[p], ix)
        y = np.einsum("i,ijk->jk", w, x[p])
        z = tp.errors(y, cols)
        np.testing.assert_allclose(z[pick], t["full_signed"], rtol=0.0, atol=2e-8)
        t.update(
            every_signed=z,
            every_prediction=y[:, 0] / y[:, 1],
            scores={tag: sum(abs(z[indices(cols, tag)]) <= 1) for tag in MODES},
        )
    return t


def study(folder, extra, source, beam, nodes, panel, out):
    info, ids, x = load(folder, extra, source, beam, nodes)
    prior = json.loads(panel.read_bytes())
    cols = tp.columns()
    info.update(
        panel=sha(panel),
        cases={},
        columns=[v[:3] for v in cols],
        replay=0.0,
        size=len(ids),
    )
    ix, w = zip(*tp.components())
    pick = np.searchsorted(ids, ix)
    np.testing.assert_array_equal(ids[pick], ix)
    for k, key in enumerate(ts.RULES):
        y = np.einsum("i,ijk->jk", w, x[k, pick])
        diff = abs(tp.errors(y, cols) - prior["cases"][key]["signed"]).max()
        if diff > 2e-8:
            raise ValueError("Frozen weights lost")
        info["replay"] = max(info["replay"], diff)
        rows = {}
        for tag in MODES:
            t = trial(x[k], ids, cols, tag)
            rows[tag] = t
            if "maximum" in t:
                break
        info["cases"][key] = rows
        print(
            key,
            [
                (tag, len(t.get("weights", [])), t.get("maximum"))
                for tag, t in rows.items()
            ],
            flush=True,
        )
        save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "nodes", "panel", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
