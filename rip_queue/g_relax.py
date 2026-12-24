"""Distance outside the allowed calibration range on the full control set."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
from math import ceil
import numpy as np
from . import g_scale as g, g_integer as exact, g_price
from .data import save, sha
from .g_return import jsonable

cb, ROOT = g.cb, g.ROOT


def next_level(s):
    if not s > 1.25:
        raise ValueError("Not a continuation beyond the ceiling")
    return (ceil(s * 1.0e6) + 10) / 1.0e6


def verify(data, labels, trial, level):
    if not level > 1.25:
        raise ValueError("Expected out-of-range diagnostic")
    ids, w = zip(*trial)
    masses = exact.pe.integer(np.array(w))
    total = sum(masses)
    if min(masses) < 0 or total <= 0:
        raise ValueError("Improper probability")
    vals = []
    factor = total * exact.pe.integer(level)
    for k in labels:
        m, c = exact.term(data, k, list(ids))
        vals.append(m @ masses + c * factor)
    j = int(np.argmin(vals))
    if vals[j] <= 0:
        raise ArithmeticError("No exact positive margin")
    return dict(
        count=len(labels) // 2,
        least=str(Fraction(vals[j], total * exact.Q**2)),
        label=labels[j],
        mass=str(Fraction(total, exact.Q)),
    )


def study():
    arch = cb.tx.Archive()
    data, l, a, b, meta = g.setup("full", arch)
    out = dict(**meta, code=sha(__file__), protocol=sha(ROOT / "relax.md"), tests={})
    seed = set(arch.index) | {i for i, w in g.tab.rec.frozen()[g.tab.rec.COMMON]["mix"]}
    mask = np.ones(a.shape[1], bool)
    for kind in ("all", "none"):
        use = g.pick(l, 1718, "merged", kind)
        labels, x, s = l[use], a[use], b[use]
        for factor in (1.04, 1.08, 1.12, 1.16):
            t = cb.game(x, s * factor, sorted(seed), mask)
            if "trial" in t:
                seed.update(i for i, w in t["trial"])
                print(kind, "start", factor * t["level"], flush=True)
                break
        else:
            raise ArithmeticError("No feasible continuation start")
        take = np.char.find(labels, "/105:") < 0
        z = g_price.minimum(data, labels[take], x[take], s[take], sorted(seed))
        print(kind, "lower without direct Q", z["lower"], flush=True)
        seed.update(i for i, w in z["trial"])
        factor = next_level(z["estimate"]) / 1.25
        r = cb.game(x, s * factor, sorted(seed), mask)
        if "trial" not in r:
            raise ArithmeticError("Merged bands change the required scale")
        level = r["level"] * factor
        test = verify(data, labels, r["trial"], level)
        w = exact.witness(data, z["dual"])
        if abs(w["lower"] - z["estimate"]) > 1.0e-7:
            raise ArithmeticError("Incorrect lower bound")
        out["tests"][kind] = dict(
            minimum=z,
            lower=w,
            strict=test,
            level=level,
            trial=r["trial"],
            out_of_range=True,
        )
        print(kind, "exact", w["lower"], level, test["count"], flush=True)
        save(ROOT / "relax.json", jsonable(out))
        del x


if __name__ == "__main__":
    study()
