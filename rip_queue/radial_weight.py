"""Which opposite offsets must be populated on the stationary library?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import radial_shared as u
from .data import save, sha
from .g_return import jsonable

ROOT, r, g, b = u.ROOT, u.r, u.g, u.b


def direction(which, n):
    t = np.zeros(n)
    t[12:14] = {"short": (1.0, 0.0), "long": (0.0, 1.0), "gap": (1.0, -1.0)}.get(
        which, (0.0, 0.0)
    )
    if not t.any():
        raise ValueError(which)
    return t


def masks(labels):
    base = (np.arange(len(labels)) < 2 * 1718) & (np.char.find(labels, "/105:") < 0)
    others = b.keep(labels, "others")
    nominal = g.pick(labels, 694, "absent", "all")
    if not np.all(~base | others):
        raise ValueError("Earlier bounds changed")
    result = {
        "others": others,
        "absent": b.keep(labels, "absent"),
        "earlier": base,
        "nominal": nominal,
    }
    if [m.sum() // 2 for m in result.values()][:3] != [2027, 1945, 1696]:
        raise ValueError("Wrong number of rows")
    return result


def study():
    r.verify("pair")
    t = r.rec.read(g.ROOT / "isolate.json")
    arch = g.cb.tx.Archive()
    data, l, a, q, meta = g.setup("full", arch)
    if meta["files"] != t["files"]:
        raise ValueError("Altered constraints")
    trial = t["tests"]["H4-40"]
    old = r.rec.read(g.ROOT / "scale-full.json")["tests"]["694/merged/all"]
    seed = set(arch.index) | {
        i for x in [*t["tests"].values(), t["ratio"], old] for i, w in x["trial"]
    }
    select = {
        name
        for row in r.rec.read(ROOT / "bound-H4.json")["tests"].values()
        for name, v in row["dual"]
    }
    tests = {}
    out = dict(
        code=sha(__file__),
        pricing=sha(u.__file__),
        protocol=sha(ROOT / "pair.sha256"),
        tests=tests,
    )
    file = ROOT / "weights.json"
    for scope, mask in masks(l).items():
        labels, x, s = l[mask], a[mask], q[mask]
        point = old if scope == "nominal" else trial
        if not set(labels) <= set(point["labels"]):
            raise ValueError("Wrong strict witness")
        check = b.exact.feasible(data, dict(point, labels=labels))
        rec = tests[scope] = dict(
            count=len(labels) // 2, feasible=check, level=point["level"], results={}
        )
        for which in ("gap", "short", "long"):
            vec = direction(which, x.shape[1])
            for endpoint, sign in [("lower", 1), ("upper", -1)]:
                y = u.objective(vec * sign)
                result = u.search(data, labels, x, s, seed, select, y)
                result["bound"] = result["lower"] * sign
                rec["results"][which + "-" + endpoint] = result
                print(scope, rec["count"], which, endpoint, result["bound"], flush=True)
                save(file, jsonable(out))
        del x


if __name__ == "__main__":
    study()
