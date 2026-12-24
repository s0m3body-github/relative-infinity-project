"""Extrema of the full angular and radial differences with one common distribution."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import bridge_expanded as big
from .g_return import jsonable
from .data import save, sha

b, cb, ROOT = big.b, big.cb, big.ROOT


def pairs(k):
    if k == "L":
        return [("target-L", "34-p2"), ("36-p2", "target-L")]
    if k == "H":
        return [("36-p2", "target-H"), ("target-H", "34-p2")]
    raise ValueError(k)


def study(k):
    arch = cb.tx.Archive()
    data, labels, a, scale, _, _, docs = cb.assemble(arch)
    files = big.inputs(data, k)
    prior = ROOT / "bounds.json"
    seed = sorted(
        set(arch.index) | {i for i, w in b.read(prior)["tests"]["A/merged"]["trial"]}
    )
    path = ROOT / f"effect-{k}.json"
    out = dict(code=sha(__file__), docs=docs, prior=sha(prior), files=files, tests={})
    drop = np.char.find(labels, "/105:") >= 0
    assert drop.sum() == 44
    a[drop] = 1.0
    for left, right in pairs(k):
        for first, last in [(left, right), (right, left)]:
            x, y = [data[key][0][:, 105] for key in (first, last)]
            if not np.all((x[:, 1] == 1) & (y[:, 1] == 1)):
                raise ValueError("Non-unit denominator")
            obj = np.column_stack([np.nextafter(x[:, 0] - y[:, 0], -np.inf), x[:, 1]])
            t = b.pb.optimum(labels, a, scale, obj, -1, seed)
            if any("/105:" in key for key, w in t["dual"]):
                raise ArithmeticError("Unexpected calibration")
            t["lower"] = b.pb.ceiling(data, t["dual"], obj, -1)
            if abs(t["lower"] - t["estimate"]) > 1.0e-7:
                raise ArithmeticError("Inconclusive price")
            t["integer"] = b.ci.verify(
                data,
                t["dual"],
                first,
                105,
                np.floor(t["lower"] * 1.0e8) / 1.0e8,
                True,
                last,
            )
            seed = sorted(set(seed) | {i for i, w in t["trial"]})
            out["tests"][f"{first}/{last}"] = t
            print(first, last, t["lower"], t["estimate"], flush=True)
            save(path, jsonable(out))


if __name__ == "__main__":
    study(sys.argv[1])
