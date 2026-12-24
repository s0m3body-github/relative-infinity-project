"""Smallest event weight outside radial flux or surface area sampling."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import json
import numpy as np
from . import finite_joint as fj, two_geometry as geo, packet_certificate as cert
from .data import save, sha
from .g_return import jsonable

tj = fj.tj
ROOT = fj.ROOT


def cost(old, w, side="both"):
    value = 0.0
    for i, j in enumerate(geo.opposite(old)):
        x = old[i][-1]
        if x <= 0:
            continue
        if side != "long":
            value += max(0.0, w[j] - w[i])
        if side != "short":
            value += max(0.0, w[i] - ((1 + x) / (1 - x)) ** 2 * w[j])
    return value


def minimum(data, labels, a, b, seed, side):
    old, _ = tj.joint.original()
    envelope = fj.fg.envelope(old)
    singles = np.flatnonzero([t[-1] != 0 for t in old])
    g = np.column_stack((envelope, np.eye(len(old))[:, singles]))
    charge = np.zeros(a.shape[1] + len(singles))
    for k, i in enumerate(singles):
        sign = "long" if old[i][-1] > 0 else "short"
        charge[envelope.shape[1] + k] = int(side in ("both", sign))
    start = [*range(g.shape[1]), *[i + len(singles) for i, w in seed if i >= len(old)]]
    x = tj.grouped(a, g)
    t = geo.price(labels, x, b, charge, start)
    del x
    t["expanded"] = tj.joint.lift(t["trial"], g)
    w = np.zeros(len(old))
    for i, p in t["expanded"]:
        if i < len(w):
            w[i] = p
    if abs(cost(old, w, side) - t["estimate"]) > 1.0e-8:
        raise ArithmeticError("Incorrect cost")
    bound, c = cert.margins(data, t["dual"], True)
    means = np.zeros(g.shape[1])
    for wt, v in zip(g, bound[: len(old)], strict=True):
        means = cert.up(means + cert.up(wt * v))
    high = np.r_[means, bound[len(old) :]]
    offset = cert.up(float(c * (Fraction(5, 4) if c >= 0 else Fraction(3, 4))))
    t["lower"] = max(0.0, -max(cert.up(cert.up(high + offset) - charge)))
    if abs(t["lower"] - t["estimate"]) > 1.0e-8:
        raise ArithmeticError("Unverified charge")
    return t


def study():
    data, _, ranges, docs = fj.inputs()
    labels, a, b = tj.system(data)
    proof = json.loads((ROOT / "joint.json").read_bytes())["tests"]
    seed = proof["all/free/both"]["example"]["mix"]
    old, _ = tj.joint.original()
    out = dict(code=sha(__file__), docs=docs, tests={}, examples={})
    for key in ["all/free/both", "finite/free/both"]:
        w = np.zeros(len(old))
        for i, p in proof[key]["example"]["mix"]:
            if i < len(w):
                w[i] = p
        out["examples"][key] = {
            side: cost(old, w, side) for side in ("short", "long", "both")
        }
    for side in ("both", "short", "long"):
        t = minimum(data, labels, a, b, seed, side)
        out["tests"][side] = t
        print(side, t["lower"], t["estimate"], t["scale"], flush=True)
        save(ROOT / "bias.json", jsonable(out))


if __name__ == "__main__":
    study()
