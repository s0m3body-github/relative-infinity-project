"""How far outside either offset angle must a central Williams solution go?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import causal_bounds as cb, packet_bound as pb
from .data import save, sha
from .g_return import jsonable

ROOT = cb.ROOT


def study():
    prior = cb.off.snap.read(ROOT / "angles.json")
    arch = cb.tx.Archive()
    data, labels, a, b, ranges, names, docs = cb.assemble(arch)
    limits = prior["sufficient"]
    base = np.arange(len(labels)) < 1900
    q = np.char.find(labels, "/105:") >= 0
    central = "34-p2/105:lower"
    cb.pref.replace(labels, a, data, "williams")
    seed = [
        i
        for i, w in cb.off.snap.read(cb.off.snap.OLD / "williams/transfer.json")[
            "tests"
        ]["williams/direct/both"]["mix"]
    ]
    out = dict(code=sha(__file__), docs=docs, prior=sha(ROOT / "angles.json"), tests={})
    for target, keep in (limits, limits[::-1]):
        name, j = target.split(":")[0].split("/")
        y = data[name][0][:, int(j)]
        mask = (base & ~q) | (labels == central) | (labels == keep)
        ids = np.unique(seed + [i for i, w in prior["tests"][keep]["trial"]])
        t = pb.optimum(labels[mask], a[mask], b[mask], y, 1, ids)
        v, c = cb.search.paths.upper(data, t["dual"], "williams")
        up = pb.cert.up
        add = up(float(c * (Fraction(5, 4) if c >= 0 else Fraction(3, 4))))
        bound = max(up(up(up(y[:, 0] + v) + add) / y[:, 1]))
        if abs(bound - t["estimate"]) > 1.0e-7:
            raise ArithmeticError("Unverified bound")
        t["bound"] = bound
        out["tests"][target] = t
        print(target, t["estimate"], bound, flush=True)
        save(ROOT / "tolerance.json", jsonable(out))


if __name__ == "__main__":
    study()
