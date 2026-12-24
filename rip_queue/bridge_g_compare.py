"""Cross-check the g change on two radial bases at fixed J=6."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import bridge_g as g, bridge_compare as c
from .data import save, sha
from .g_return import jsonable

ROOT = c.ROOT


def contribution(z):
    p = sum(
        c.WEIGHT @ np.array([r * r + i * i for r, i in spins])
        for a, l, spins in z["columns"]
        if a == z["visible"][2]
    )
    return np.pi * 13 / c.KI2 * p


def study():
    filename = ROOT / "compare.json"
    old = c.read(filename)
    x = {k: {0: old["rows"]["6"][k]["direct"]} for k in "AH"}
    x["A"][4] = old["checks"]["g"]["direct"]
    out = dict(source=sha(filename), code=sha(__file__), inputs={}, tests=x)
    for k, i in g.plan():
        path = ROOT / "gprobe" / f"{k}-{i}.json"
        z = c.read(path)
        if (
            z["code"] != sha(g.__file__)
            or tuple(z["counts"]) != g.config(k, i).counts
            or z["defect"] > 2.0e-6
        ):
            raise ValueError("Invalid g probe")
        levels = np.array([v[2] for v in z["orbitals"] if v[0] == 4])
        assert len(levels) == i
        norm = np.sum(
            [np.sum(np.square(pair), axis=1) for a, l, pair in z["columns"]], axis=0
        )
        np.testing.assert_allclose(norm, [1, 1], rtol=0.0, atol=2.0e-6)
        x[k][i] = contribution(z)
        out["inputs"][path.name] = dict(
            sha=sha(path), defect=z["defect"], energies=levels, methods=z["methods"]
        )
    out["radial"] = {i: x["H"][i] - x["A"][i] for i in [0, 1, 4]}
    for k in x:
        print(k, [x[k][i] for i in [0, 1, 4]], x[k][1] - x[k][0], x[k][4] - x[k][0])
    print("H-A", out["radial"])
    save(ROOT / "g.json", jsonable(out))


if __name__ == "__main__":
    study()
