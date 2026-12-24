"""Re-solve each constrained problem using the earlier support only as a starting set."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_joint as fj
from .data import save, sha
from .g_return import jsonable

tj = fj.tj
ROOT = fj.ROOT


def study():
    data, _, ranges, docs = fj.inputs()
    first = json.loads((ROOT / "joint.json").read_bytes())
    if first["docs"] != docs or first["ranges"] != jsonable(ranges):
        raise ValueError("Incompatible inputs")
    out = dict(
        source=sha(ROOT / "joint.json"),
        solver=sha(fj.__file__),
        code=sha(__file__),
        tests={},
    )
    gs = fj.groups()
    for family in dict.fromkeys(k.split("/")[0] for k in first["tests"]):
        use = fj.extract(data, fj.subset(ranges, family))
        labels, a, b = tj.system(use)
        space = np.array([k.split("/")[0] for k in labels])
        no_q = np.char.find(labels, "/105:") < 0
        for name, old in first["tests"].items():
            f, g, mode = name.split("/")
            if f != family:
                continue
            groups = gs[g]
            ix = no_q & (~np.isin(space, tj.FOLDS) if mode == "nominal" else True)
            x = a[ix]
            if groups is not None:
                x = tj.grouped(x, groups)
            seed = [i for i, w in old["minimum"]["trial"]]
            t = tj.pt.threshold(labels[ix], x, b[ix], seed)
            if abs(old["minimum"]["estimate"] - t["estimate"]) > 1e-8:
                raise ArithmeticError("Repriced scale changed")
            proof = tj.pe.verify(
                {k: v[:2] for k, v in use.items()},
                old["minimum"]["dual"],
                groups=groups,
            )
            if abs(t["estimate"] - proof["minimum_lower"]) > 1.0e-7:
                raise ArithmeticError("Upper and lower bounds disagree")
            out["tests"][name] = dict(solve=t, integer=proof)
            print(name, t["estimate"], proof["minimum_lower"], flush=True)
            save(ROOT / "recheck.json", jsonable(out))
            del x
        del use, a


if __name__ == "__main__":
    study()
