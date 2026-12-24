"""Price every large-library launch after adding one full p orbital to the 36 target."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import coherence_interior as ci
from .data import save, sha
from .g_return import jsonable

lib = ci.s.lib
tp = ci.tp
cs = ci.cs


def join(a, b):
    if a.shape[:-2] != b.shape[:-2] or a.shape[-1] != b.shape[-1]:
        raise ValueError("Mismatched launches")
    return np.concatenate([a, b], axis=-2)


def stages(label):
    return ("nominal",) if label == "coherent" else tuple(reversed(cs.MODES))


def column(det, i, laws, rates):
    if not len(laws):
        return np.empty((2, 5, 0, 64, 2)), 0.0
    shape = ci.rp.SHAPES[i]
    x, w = tp.gp.plan(shape)
    w = w[list(ci.s.ts.FAMILIES)]
    use = w.sum(axis=0) > 0
    z, err = ci.cr.tr.evaluate(det, shape, laws, rates, x[use], lib.KEYS)
    return (
        np.einsum("fx,klxij->kflij", w[:, use], z[..., ci.PICK, :], optimize=True),
        err,
    )


def study(source, nodes, full, compare, out, limit):
    out.mkdir(exist_ok=True, parents=True)
    prior = nodes / "library.json"
    old = json.loads(prior.read_bytes())
    ref = json.loads(compare.read_bytes())
    if old["inputs"]["transit_library.py"] != sha(lib.__file__) or ref["score"] != sha(
        prior
    ):
        raise ValueError("Changed weights")
    waves = [sha(ci.d.p.full.path(full, *ci.FULL, j)) for j in range(113)]
    if ref["cases"]["cell-both"]["fresh"]["36-p1"]["inputs"] != waves:
        raise ValueError("Changed atom")
    info = dict(
        code=sha(__file__),
        detector=sha(ci.__file__),
        law=sha(ci.cr.tr.__file__),
        library=sha(prior),
        compare=sha(compare),
        waves=waves,
    )
    signature = ci.s.digest(info)
    stamp = ci.s.digest(old["inputs"])
    det = ci.larger(full)
    digest = hashlib.sha256()
    parts = []
    numbers = []
    worst = 0.0
    for i in range(320 if limit is None else limit):
        path = nodes / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        fit = source / path.name
        dest = out / path.name
        with np.load(fit, allow_pickle=False) as rec:
            rates = rec["rate"]
        laws = lib.active(i, rates)
        with np.load(path, allow_pickle=False) as rec:
            if (
                str(rec["stamp"]) != stamp
                or str(rec["fit"]) != sha(fit)
                or int(rec["index"]) != i
            ):
                raise ValueError("Wrong atom")
            np.testing.assert_array_equal(laws, rec["laws"])
            data = rec["data"]
        if not dest.exists():
            v, err = column(det, i, laws, rates[laws])
            temp = dest.with_suffix(".tmp.npz")
            np.savez(
                temp, data=v, defect=err, signature=signature, fit=sha(fit), laws=laws
            )
            temp.replace(dest)
        with np.load(dest, allow_pickle=False) as rec:
            if str(rec["signature"]) != signature or str(rec["fit"]) != sha(fit):
                raise ValueError("Stale columns")
            np.testing.assert_array_equal(laws, rec["laws"])
            v = rec["data"]
            if (
                v.shape != (2, 5, len(laws), 64, 2)
                or not np.isfinite(v).all()
                or np.any(v[..., 1] <= 0)
                or not float(rec["defect"]) < 1.0e-8
            ):
                raise ArithmeticError("Invalid counts")
            parts.append(join(data, v))
            worst = max(worst, float(rec["defect"]))
            numbers.append(i * 192 + laws)
        if i % 10 == 9:
            print(i + 1, 320, flush=True)
    if limit is not None:
        return
    if digest.hexdigest() != old["digest"]:
        raise ValueError("Changed library")
    ids = lib.ids(np.concatenate(numbers))
    x = np.concatenate(parts, axis=2).reshape(2, len(ids), 974, 2)
    del parts
    if len(ids) != 58860 or not np.all(np.diff(ids) > 0):
        raise ValueError("Unexpected columns")
    names = np.r_[ids, ids + lib.OFFSET]
    y = x.reshape(-1, 974, 2)
    cols, _ = ci.select("both", True)
    info.update(defect=worst, replay={}, cases={}, columns=[v[:3] for v in cols])
    for key in ("cell-both", "mixed-both"):
        z = tp.errors(cs.r.project(y, names, old["cases"][key]["weights"]), cols)
        want = ref["cases"][key]["signed"]
        np.testing.assert_allclose(z, want, atol=2.0e-7, rtol=0.0)
        info["replay"][key] = max(abs(z - want))
    for label, q, table in (
        ("cell", ids + lib.OFFSET, x[1]),
        ("mixed", names, y),
        ("coherent", ids, x[0]),
    ):
        tests = info["cases"][label] = {}
        for mode in stages(label):
            c, pick = ci.select(mode, True)
            start = cs.pr.seed(c) + [j for j, t in enumerate(c) if t[0] in (16.5, 30)]
            t = tests[mode] = cs.pr.price(table[:, pick], c, q, start)
            if "weights" in t:
                t["transfer"] = tp.errors(cs.r.project(y, names, t["weights"]), cols)
            print(label, mode, t.get("maximum"), len(t.get("weights", [])), flush=True)
            save(out / "extended.json", jsonable(info))
            if "weights" in t:
                break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "nodes", "full", "compare", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--limit", type=int)
    study(**vars(p.parse_args()))
