"""Minimum path probabilities and common optical scale before offset transfer."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import json
import numpy as np
from . import finite_joint as fj, two_preference as pref
from .data import save, sha
from .g_return import jsonable

tj = fj.tj
ROOT = fj.ROOT
cert = pref.cert


def upper(data, dual, name):
    v, c = cert.margins(data, [(k, w) for k, w in dual if "/105:" not in k], True)
    for key, w in dual:
        if "/105:" in key:
            if w <= 0:
                raise ValueError("Nonpositive dual")
            n, d = data[key.split("/")[0]][0][:, 105].T
            side = key.split(":")[-1]
            limit = pref.edges(name)[side == "upper"]
            v = cert.up(v + cert.up(w * cert.round_up(n, d, limit, side)))
    return v, c


def minimum(data, labels, a, b, seed, indices, name):
    y = np.zeros((a.shape[1], 2))
    y[:, 1] = 1.0
    y[indices, 0] = 1.0
    t = pref.geo.pb.optimum(labels, a, b, y, -1, seed)
    v, c = upper(data, t["dual"], name)
    offset = cert.up(float(c * (Fraction(5, 4) if c >= 0 else Fraction(3, 4))))
    t["lower"] = max(0.0, -max(cert.up(cert.up(v + offset) - y[:, 0])))
    if abs(t["lower"] - t["estimate"]) > 1.0e-7:
        raise ArithmeticError("Unverified probability")
    return t


def study():
    data, _, ranges, docs = fj.inputs()
    out = dict(code=sha(__file__), docs=docs, tests={})
    for family, name in (("all", "williams"), ("all", "merged"), ("finite", "merged")):
        sel = fj.subset(ranges, family)
        use = data.copy()
        if family != "all":
            use = {k: (*v, *data[k][2:]) for k, v in fj.extract(data, sel).items()}
        labels, a, b = tj.system(use)
        pref.replace(labels, a, use, name)
        source = ROOT / (
            "williams/transfer.json" if name == "williams" else "transfer.json"
        )
        key = "williams/direct/both" if name == "williams" else family + "/free/both"
        fit = json.loads(source.read_bytes())["tests"][key]
        seed = np.searchsorted(sel, [i for i, w in fit["mix"]])
        np.testing.assert_array_equal(sel[seed], [i for i, w in fit["mix"]])
        tag = family + "/" + name
        out["tests"][tag] = r = dict(source=sha(source))
        t = tj.pt.threshold(labels, a, b, seed)
        v, c = upper(use, t["dual"], name)
        if c <= 0:
            raise ArithmeticError("Nonpositive scale coefficient")
        t["lower"] = np.nextafter(float(-Fraction(max(v)) / c), -np.inf)
        if abs(t["estimate"] - t["lower"]) > 1.0e-7:
            raise ArithmeticError("Unverified scale")
        for what, indices in (
            ("scale", None),
            ("both", [3, 11]),
            ("3", [3]),
            ("11", [11]),
        ):
            if indices is not None:
                t = minimum(use, labels, a, b, seed, indices, name)
            t["trial"] = [(int(sel[i]), w) for i, w in t["trial"]]
            r[what] = t
            print(tag, what, t["lower"], t["estimate"], flush=True)
            save(ROOT / "paths.json", jsonable(out))
        del a, use


if __name__ == "__main__":
    study()
