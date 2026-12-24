"""Reconstruct strict feasibility and separating inequalities on the stored binary data."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import sys
import numpy as np
from . import g_scale as g, packet_exact as pe
from .data import save, sha
from .g_return import jsonable

cb, ROOT, Q = g.cb, g.ROOT, pe.Q


def term(data, label, ids=slice(None)):
    key, side = label.split(":")
    k, *path = key.split("/")
    i = int(path[-1])
    y, h, *custom = data[k]
    if side not in ("upper", "lower"):
        raise ValueError(label)
    if len(path) == 2:
        if path[0] != "n3" or h is None:
            raise ValueError(label)
        row = pe.st.h.td.readings()[i]
        sign = 1 if side == "upper" else -1
        limit = sign * (2 * pe.integer(row[side]) - pe.integer(row["observed"]))
        return -sign * Q * pe.integer(h[ids, i]), limit
    if len(path) != 1:
        raise ValueError(label)
    r = custom[0][i] if custom else pe.st.h.km.ROWS[i]
    if not (r["priority"] or k.endswith("-100") and i < 25):
        raise ValueError(label)
    limit = r[side] if i != 105 else cb.pref.edges("merged")[side == "upper"]
    return pe.pair(y[ids, i], limit, side), 0


def witness(data, dual):
    totals = 0
    scale = 0
    for name, w in dual:
        if not w > 0 or "/105:" in name:
            raise ValueError(name)
        m, c = term(data, name)
        totals += pe.integer(w) * m
        scale += pe.integer(w) * c
    ix = int(np.argmax(totals))
    top = int(totals[ix])
    r = dict(
        columns=len(totals),
        terms=len(dual),
        closest=ix,
        intercept=str(Fraction(top, Q**3)),
        scale=str(Fraction(scale, Q**2)),
        upper_third=[k for k, w in dual if "/n3/" in k and k.endswith(":upper")],
        lower_third=[k for k, w in dual if "/n3/" in k and k.endswith(":lower")],
    )
    if scale > 0:
        r["lower"] = np.nextafter(float(Fraction(-top, Q * scale)), -np.inf)
    r["maximum"] = str(
        Fraction(top, Q**3)
        + Fraction(scale, Q**2) * Fraction(5 if scale >= 0 else 3, 4)
    )
    return r


def feasible(data, t):
    indices, v = zip(*t["trial"])
    w = pe.integer(np.array(v))
    total = sum(w)
    level = pe.integer(t["level"])
    if min(w) < 0 or not total > 0 or not 3 * Q <= 4 * level <= 5 * Q:
        raise ValueError("Invalid trial")
    margins = []
    for label in t["labels"]:
        m, c = term(data, label, list(indices))
        margins.append(m @ w + level * c * total)
    ix = int(np.argmin(margins))
    if margins[ix] <= 0:
        raise ArithmeticError("Nonpositive exact margin")
    return dict(
        count=len(margins) // 2,
        mass=str(Fraction(total, Q)),
        least=str(Fraction(margins[ix], Q * Q * total)),
        label=t["labels"][ix],
    )


def study(scope):
    data, l, a, b, meta = g.setup(scope, cb.tx.Archive())
    del a
    path = ROOT / f"scale-{scope}.json"
    report = g.tab.rec.read(path)
    if meta["files"] != report["files"]:
        raise ValueError("Inputs have changed")
    out = dict(code=sha(__file__), source=sha(path), tests={})
    for mode in ("merged", "absent"):
        name = f"1718/{mode}/all"
        t = report["tests"][name]
        assert list(l[g.pick(l, 1718, mode, "all")]) == t["labels"]
        if "trial" in t:
            out["tests"][name] = feasible(data, t)
        if mode == "absent":
            if "minimum" in t:
                w = witness(data, t["minimum"]["dual"])
                assert abs(w["lower"] - t["minimum"]["estimate"]) < 1.0e-7
            else:
                w = witness(data, t["dual"])
                assert Fraction(w["maximum"]) < 0
            out["tests"]["bound"] = w
    save(ROOT / f"integer-{scope}.json", jsonable(out))
    print(out["tests"], flush=True)


if __name__ == "__main__":
    study(sys.argv[1])
