"""Diagnostic deletions of computational repetitions, retaining the original scores."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import g_scale as g, g_integer
from .data import save, sha
from .g_return import jsonable

cb, pb, ROOT = g.cb, g.big.b.pb, g.ROOT


def keep(names, hold):
    prefixes = {
        "H4": "atom-H4/",
        "A4": "atom-A4/",
        "L": "target-L/",
        "H4-40": "atom-H4/61:",
    }
    if hold not in prefixes:
        raise ValueError(hold)
    return ~np.char.startswith(names, prefixes[hold])


def study():
    arch = cb.tx.Archive()
    data, l, a, b, meta = g.setup("full", arch)
    out = dict(**meta, code=sha(__file__), protocol=sha(ROOT / "isolate.md"), tests={})
    path = ROOT / "isolate.json"
    seed = set(arch.index) | {i for i, w in g.tab.rec.frozen()[g.tab.rec.COMMON]["mix"]}
    for omit in ("H4", "A4", "L", "H4-40"):
        sel = keep(l, omit)
        t = g.proof(data, l[sel], a[sel], b[sel], arch, sorted(seed))
        t.update(labels=l[sel], count=sel.sum() // 2)
        out["tests"][omit] = t
        if "trial" in t:
            seed.update(i for i, w in t["trial"])
            t["exact"] = g_integer.feasible(data, t)
            idx, w = zip(*t["trial"])
            m = a[:, idx] @ w + b * t["level"]
            t["other"] = {
                key: margin for key, margin in zip(l, m, strict=True) if margin < 0
            }
            if min(m) >= 0:
                raise ArithmeticError("Inconsistent full proof")
        print(
            omit,
            t["count"],
            t.get("proof", {}).get("maximum"),
            len(t.get("trial", [])),
            list(t.get("other", {})),
            flush=True,
        )
        save(path, jsonable(out))
    if "trial" in t:
        sel &= np.char.find(l, "/105:") < 0
        y = data["atom-H4"][0][:, 61]
        r = pb.optimum(l[sel], a[sel], b[sel], y, -1, sorted(seed))
        r["lower"] = pb.ceiling(data, r["dual"], y, -1)
        if abs(r["lower"] - r["estimate"]) > 1.0e-7:
            raise ArithmeticError("Unverified bound")
        out["ratio"] = r
        print("lower", r["lower"], flush=True)
        save(path, jsonable(out))


if __name__ == "__main__":
    study()
