"""Can every encounter use the same probability of reaching a two-sided boundary?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)
import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_pair as pair
from .data import save, sha
from .g_return import jsonable

ga = pair.ga
pr = ga.pr
OFFSET = 8 * pr.STRIDE


def interpolate(a, b, p):
    if not 0 <= p <= 1:
        raise ValueError("Invalid probability")
    return (1 - p) * a + p * b


def expand(weights, p):
    return [
        (k + s, w * q)
        for k, w in weights
        for s, q in ((0, 1 - p), (OFFSET, p))
        if w * q > 0
    ]


def study(folder, extra, nodes, source, controls, price, panel, out):
    info, ids, x = ga.read(folder, extra, nodes, source, controls, price)
    old = json.loads(panel.read_bytes())
    if (
        old["digest"] != info["digest"]
        or old["control_digest"] != info["control_digest"]
    ):
        raise ValueError("Stale sweep")
    mask = pair.pick(ids, [])
    base = ids[mask]
    p = np.searchsorted(ids, base + OFFSET)
    np.testing.assert_array_equal(ids[p], base + OFFSET)
    a, b = x[mask], x[p]
    del x
    cols = ga.columns()
    use = pr.seed(cols)
    info.update(
        share=sha(__file__), panel=sha(panel), intervals=[], tests={}, size=len(base)
    )
    todo = [(0.0, 1.0)]
    while todo:
        lo, hi = todo.pop()
        mid = (lo + hi) / 2
        y = np.concatenate((interpolate(a, b, lo), interpolate(a, b, hi)))
        t = pr.price(y, cols, np.r_[base, base + OFFSET], use)
        del y
        print(lo, hi, t.get("maximum"), flush=True)
        if "maximum" in t:
            info["intervals"].append(dict(lo=lo, hi=hi, **t))
        else:
            t = pr.price(interpolate(a, b, mid), cols, base, use)
            info["tests"][str(mid)] = t
            if "weights" in t:
                z = dict(
                    t,
                    weights=expand(t["weights"], mid),
                    all_signed=t["full_signed"],
                    all_prediction=t["full_prediction"],
                    all_passes=len(cols),
                )
                info["cases"]["common-all"] = z
                info["fraction"] = mid
                break
            if hi - lo < 1e-6 or len(info["tests"]) > 128:
                raise ArithmeticError("Unresolved common fraction")
            todo.extend([(mid, hi), (lo, mid)])
        save(out, jsonable(info))
    if not info["cases"]:
        v = sorted((r["lo"], r["hi"]) for r in info["intervals"])
        if [t[0] for t in v] + [1.0] != [0.0] + [t[1] for t in v]:
            raise ArithmeticError("Uncovered probability")
    save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in (
        "folder",
        "extra",
        "nodes",
        "source",
        "controls",
        "price",
        "panel",
        "out",
    ):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
