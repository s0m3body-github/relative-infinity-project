"""Retain both readings of the 3s error bar and verify common-scale witnesses."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction as F
import numpy as np
from . import radial_replacement as u
from .data import save, sha
from .g_return import jsonable

r, g, ROOT = u.r, u.g, u.ROOT
PANELS = ("34", "36", "atom-A", "atom-H", "atom-A7", "atom-H7")


def edges(mark):
    y = F(mark["observed"])
    return 2 * F(mark["lower"]) - y, min(2 * F(mark["upper"]) - y, F(mark["edge"]))


def evaluate(t, data, labels, lo, hi):
    point = u.b.exact.feasible(data, dict(t, labels=labels))
    ids, weights = zip(*t["trial"])
    w = [F(float(m)) for m in weights]
    s = F(float(t["level"]))
    extra = {}
    for name in PANELS:
        y = sum(m * F(float(data[name][1][i, 17])) for m, i in zip(w, ids)) / sum(w)
        a, b = y - s * lo, s * hi - y
        extra[name] = dict(y=float(y), low=str(a), high=str(b), inside=min(a, b) > 0)
    return dict(trial=t["trial"], level=t["level"], exact=point, native=extra)


def study():
    r.verify("native")
    mark = r.g_marks.native()
    lo, hi = edges(mark)
    file = ROOT / "replacement.json"
    old = r.rec.read(file)["tests"]["seven/1718/merged"]
    data, l, a, q, seed = u.system()
    mask = g.pick(l, 1718, "merged", "all") & u.corner(l, "seven")
    labels = l[mask]
    if len(labels) != 4108:
        raise ValueError("Wrong scope")
    t = evaluate(old, data, labels, lo, hi)
    if {k for k, y in t["native"].items() if not y["inside"]} != {"atom-H"}:
        raise ArithmeticError("Original edge regression")
    path = ROOT / "native.json"
    tests = {"converted": t}
    out = dict(
        code=sha(__file__), freeze=sha(ROOT / "native.sha256"), marks=mark, tests=tests
    )
    seed.update(i for i, v in t["trial"])
    # Intersect original and native intervals on the very same rows.
    scale = q[mask].copy()
    for key in PANELS:
        for side, cap in (("lower", -float(lo)), ("upper", float(hi))):
            (i,) = np.flatnonzero(labels == key + "/n3/17:" + side)
            scale[i] = min(scale[i], np.nextafter(cap, -np.inf))
    t = g.cb.game(a[mask], scale, sorted(seed), np.ones(a.shape[1], bool))
    if "trial" not in t:
        raise ArithmeticError("Need a separate exclusion witness")
    new = tests["both"] = evaluate(t, data, labels, lo, hi)
    if not all(x["inside"] for x in new["native"].values()):
        raise ArithmeticError("Native bound")
    for tag, v in tests.items():
        print(
            tag,
            len(v["trial"]),
            v["level"],
            [x["y"] for x in v["native"].values()],
            flush=True,
        )
    save(path, jsonable(out))


if __name__ == "__main__":
    study()
