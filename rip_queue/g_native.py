"""Sensitivity of the maximum passing count to the native 3s upper tip."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import g_integer as check, g_marks as marks, g_isolate
from .data import save, sha
from .g_return import jsonable

ROOT, g = marks.ROOT, check.g
SOURCE = ROOT / "isolate.json"


def old():
    return g.tab.rec.read(SOURCE)["tests"]["H4-40"]["third"]["atom-H"]["prediction"][17]


def upper(k):
    return k.endswith("/n3/17:upper")


def study():
    arch = g.cb.tx.Archive()
    data, l, a, b, meta = g.setup("full", arch)
    use = g_isolate.keep(l, "H4-40")
    labels = l[use]
    mask = np.array([upper(k) for k in labels])
    assert mask.sum() == 6 and len(labels) == 4106
    level = b[use]
    edge = marks.native()["edge"]
    assert np.all(level[mask] > edge)
    level[mask] = edge
    seed = set(arch.index)
    for t in g.tab.rec.read(SOURCE)["tests"].values():
        seed.update(i for i, w in t["trial"])
    r = g.cb.game(a[use], level, sorted(seed), np.ones(a.shape[1], bool))
    r["labels"] = labels
    r["strict_original"] = check.feasible(data, r)
    ids, v = zip(*r["trial"])
    w = check.pe.integer(np.array(v))
    new = {}
    for name in labels[mask]:
        key = name.split("/")[0]
        y = Fraction(
            w @ check.pe.integer(data[key][1][list(ids), 17]), sum(w) * check.Q
        )
        if y > Fraction(r["level"]) * Fraction(edge):
            raise ArithmeticError("Tighter endpoint failed")
        new[key] = float(y)
    n, m = w @ check.pe.integer(data["atom-H4"][0][list(ids), 61])
    r.update(
        code=sha(__file__),
        source=sha(SOURCE),
        protocol=sha(ROOT / "native.md"),
        edge=edge,
        old=old(),
        tighter=new,
        ratio=float(Fraction(n, m)),
    )
    print(len(v), r["level"], r["ratio"], new, flush=True)
    save(ROOT / "native.json", jsonable(r))


if __name__ == "__main__":
    study()
