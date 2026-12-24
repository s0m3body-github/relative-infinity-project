"""Minimum integrated 3s when the third shell is entirely withheld."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import g_scale as g
from .data import save, sha
from .g_return import jsonable

cb, pb, ROOT = g.cb, g.big.b.pb, g.ROOT


def keep(l, n):
    if n not in (1718, 694):
        raise ValueError(n)
    return g.pick(l, n, "absent", "none") & (np.char.find(l, "/n3/") < 0)


def study(scope):
    if scope not in ("base", "full"):
        raise ValueError(scope)
    arch = cb.tx.Archive()
    data, l, a, s, _, _, docs = cb.assemble(arch)
    tags = ["H", "A"] if scope == "base" else ["H4", "A4"]
    g.tab.inputs(data, tags)
    files = {tag: sha(ROOT / f"atom-{tag}.json") for tag in tags}
    seed = set(arch.index) | {i for i, w in g.tab.rec.frozen()[g.tab.rec.COMMON]["mix"]}
    out = dict(
        code=sha(__file__),
        docs=docs,
        files=files,
        protocol=sha(ROOT / "blind.md"),
        tests={},
    )
    path = ROOT / f"blind-{scope}.json"
    for n in (1718, 694):
        use = keep(l, n)
        labels, x, b = l[use], a[use], s[use]
        assert len(b) == 2 * (1656 if n == 1718 else 648) and not b.any()
        for tag in tags[: 2 if n == 1718 else 1]:
            v = data["atom-" + tag][1][:, 17]
            y = np.column_stack([v, np.ones_like(v)])
            r = pb.optimum(labels, x, b, y, -1, sorted(seed))
            if any("/105:" in k or "/n3/" in k for k, w in r["dual"]):
                raise ArithmeticError("Leakage")
            r["bound"] = pb.ceiling(data, r["dual"], y, -1)
            if abs(r["estimate"] - r["bound"]) > 1.0e-7:
                raise ArithmeticError("Inconclusive price")
            r["count"] = len(b) // 2
            seed.update(i for i, w in r["trial"])
            out["tests"][f"{n}/{tag}"] = r
            print(tag, n, r["count"], r["bound"], r["estimate"], flush=True)
            save(path, jsonable(out))
        del x


if __name__ == "__main__":
    study(sys.argv[1])
