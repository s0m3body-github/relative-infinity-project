"""Recompute the stationary library for two adjacent energies on all six targets."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_transfer as tx
from .data import save, sha
from .g_return import jsonable

ROOT, p, snap, fr, st, tj = tx.ROOT, tx.p, tx.snap, tx.fr, tx.st, tx.tj
DIR = ROOT / "offset-library"
ENERGIES = (54.3943, 54.3944)


def batches(cat):
    for i, j, group, factory in [
        (159, 17257, "packet", None),
        (17257, 34083, "supply", None),
        (34083, 70989, "two", p.cf.ts.Bank),
    ]:
        assert all(g == group for g, _ in cat[i:j])
        yield group, np.array([args for _, args in cat[i:j]]), factory
    for kind, width in fr.ft.OPTIONS:
        yield kind + "-" + width, fr.ft.specs(kind, width), fr.ft.fs.bank(
            kind, fr.ft.fs.WIDTHS[width]
        )


def study():
    DIR.mkdir(exist_ok=True)
    file = DIR / "manifest.json"
    arch = tx.Archive()
    cat = fr.catalog()
    meta = dict(
        code=sha(__file__),
        archive=arch.files,
        catalog=sha(snap.OLD / "joint.json"),
        length=len(cat),
    )
    out = snap.read(file) if file.exists() else dict(meta=meta, files={})
    if out["meta"] != meta:
        raise ValueError("Changed inputs")
    libraries = list(batches(cat))
    model = st.p.ds.sw.Model(st.h.LIVE)
    for e in ENERGIES:
        for key, d, digest in fr.fresh(model, ROOT):
            if d.e != e:
                continue
            path = DIR / (key + ".npy")
            if key in out["files"] and sha(path) == out["files"][key]["sha"]:
                continue
            print("begin", key, flush=True)
            stack = [
                np.stack(
                    [d.counts(*fr.scatter(d.packets, event)) for event in cat[:159]]
                )
            ]
            balance = 0.0
            for group, spec, factory in libraries:
                if factory is None:
                    r = st.evaluate(d, spec, coupled=group == "supply")
                else:
                    r = tj.tp.evaluate(d, spec, factory=factory)
                balance = max(balance, r["defect"])
                stack.append(r["counts"])
            y = np.concatenate(stack)
            err = np.max(abs(y[arch.index] - arch.saved[key][0][:, 0]))
            if len(y) != len(cat) or err > 2.0e-9:
                raise ArithmeticError(("Different offset replay", key, err))
            if np.min(y[:, :, 1]) <= 0:
                raise ValueError("Bad count")
            np.save(path, y)
            out["files"][key] = dict(
                sha=sha(path), source=digest, balance=balance, error=err
            )
            save(file, jsonable(out))
            print(key, balance, err, flush=True)
            del stack, y


if __name__ == "__main__":
    study()
