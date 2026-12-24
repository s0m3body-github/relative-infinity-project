"""Common longer-path probability and direct optical scale sensitivity."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import two_geometry as geo, two_joint as tj, packet_certificate as cert
from .data import save, sha
from .g_return import jsonable


def groups(old, lo, hi):
    """Cover every conditional longer-path probability in the closed interval."""
    if not 0 <= lo <= hi <= 1:
        raise ValueError("Invalid probability range")
    paths = []
    for i, j in enumerate(geo.opposite(old)):
        if j == i:
            v = np.zeros(len(old))
            v[i] = 1.0
            paths.append(v)
        elif old[i][-1] > 0:
            for p in ([lo] if lo == hi else [lo, hi]):
                v = np.zeros(len(old))
                v[i], v[j] = p, 1 - p
                paths.append(v)
    return np.stack(paths, axis=1)


def edges(name):
    t = tj.st.h.adjudication.evidence()
    return t["merged"] if name == "merged" else t["intervals"][name]


def replace(labels, a, data, name):
    lo, hi = edges(name)
    for i, label in enumerate(labels):
        if "/105:" in label:
            n, d = data[label.split("/")[0]][0][:, 105].T
            a[i] = n - lo * d if label.endswith(":lower") else hi * d - n


def optimize(labels, a, b):
    # Homogeneous variables consist of path weights and a scale excess t.
    # Normalize by total path weight W afterwards. Then s = 3/4 + t/W.
    x = np.empty((len(a) + 1, a.shape[1] + 1))
    np.add(a, 0.75 * b[:, None], out=x[:-1, :-1])
    x[:-1, -1] = b
    x[-1] = 0.5
    x[-1, -1] = -1
    r = tj.scan.game([*labels, "cap"], x)
    if r["lower"] > 0:
        t = dict(r["trial"]).get(a.shape[1], 0.0)
        r["mix"] = [(i, w / (1 - t)) for i, w in r["trial"] if i < a.shape[1]]
        r["level"] = 0.75 + t / (1 - t)
        i, w = zip(*r["mix"])
        margin = a[:, i] @ w + r["level"] * b
        if min(margin) <= 0 or r["level"] > 1.25 or abs(sum(w) - 1) > 1e-12:
            raise ArithmeticError("Invalid calibrated trial")
    elif r["upper"] >= 0:
        raise ArithmeticError("Inconclusive price")
    return r


def verify(data, dual, g, name):
    ordinary = [(k, w) for k, w in dual if k != "cap" and "/105:" not in k]
    v, c = cert.margins(data, ordinary, True)
    for key, w in dual:
        if "/105:" in key:
            if w <= 0:
                raise ArithmeticError("Wrong sign")
            n, d = data[key.split("/")[0]][0][:, 105].T
            side = key.split(":")[-1]
            limit = edges(name)[side == "upper"]
            v = cert.up(v + cert.up(w * cert.round_up(n, d, limit, side)))
    if g is not None:
        part = np.zeros(g.shape[1])
        np.testing.assert_array_equal(g.sum(axis=0), 1.0)
        for wt, bound in zip(g, v[:len(g)], strict=True):
            part = cert.up(part + cert.up(wt * bound))
        v = np.r_[part, v[len(g):]]
    m = c * (Fraction(5, 4) if c > 0 else Fraction(3, 4))
    high = max(cert.up(v + cert.up(float(m))))
    if high >= 0:
        raise ArithmeticError("Unverified exclusion")
    return dict(maximum=high, coefficient=str(c), columns=len(v))


def study(root=tj.ROOT):
    data, _ = tj.inputs(root, [*tj.tc.pc.KEYS, "spin"])
    old, _ = tj.joint.original()
    labels, a, b = tj.system(data)
    out = dict(code=sha(__file__), source=sha(root / "controls/manifest.json"), tests={})

    def test(name, lo=None, hi=None):
        replace(labels, a, data, name)
        g = None if lo is None else groups(old, lo, hi)
        r = optimize(labels, a if g is None else tj.grouped(a, g), b)
        if "mix" in r:
            if g is not None:
                r["mix"] = tj.joint.lift(r["mix"], g)
        else:
            r["proof"] = verify(data, r["dual"], g, name)
        key = name if g is None else f"{name}-{lo:g}-{hi:g}"
        out["tests"][key] = r
        save(root / "preference.json", jsonable(out))
        print(key, r.get("level"), r.get("proof", {}).get("maximum"), flush=True)
        return "mix" in r

    for name in ("williams", "james"):
        test(name)
    for p in (0.75, 1.0, 0.625, 0.875):
        if test("merged", p, p):
            for name in ("williams", "james"):
                test(name, p, p)
            break
    else:
        todo = [(0.5, 1.0)]
        while todo:
            lo, hi = todo.pop()
            if not test("merged", lo, hi):
                continue
            mid = (lo + hi) / 2
            if test("merged", mid, mid) or hi - lo <= 1/64:
                break
            todo.extend([(lo, mid), (mid, hi)])


if __name__ == "__main__":
    study()
