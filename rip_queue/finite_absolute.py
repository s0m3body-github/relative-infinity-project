"""Which absolute interval can a fit to both folds reach without the merged cut?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_joint as fj, packet_bound as pb, two_preference as pref
from .data import save, sha
from .g_return import jsonable

tj = fj.tj
ROOT = fj.ROOT


def study():
    data, _, ranges, docs = fj.inputs()
    out = dict(code=sha(__file__), docs=docs, tests={})
    prior = json.loads((ROOT / "joint.json").read_bytes())["tests"]
    labels, x, scale = tj.system(data)
    no_q = np.char.find(labels, "/105:") < 0
    a, b = x[no_q], scale[no_q]
    del x
    for family in ("all", "finite"):
        sel = fj.subset(ranges, family)
        use = data if family == "all" else fj.extract(data, sel)
        if family != "all":
            use = {k: (*v, *data[k][2:]) for k, v in use.items()}
        y = a if family == "all" else a[:, sel]
        seed = [i for i, w in prior[family + "/free/both"]["minimum"]["trial"]]
        for atom in ("34-p2", "34"):
            q = use[atom][0][:, 105]
            t = pb.optimum(labels[no_q], y, b, q, 1, seed)
            t["bound"] = pb.ceiling(use, t["dual"], q, 1)
            if abs(t["bound"] - t["estimate"]) > 1.0e-7:
                raise ArithmeticError("Unverified bound")
            out["tests"][family + "/" + atom] = t
            save(ROOT / "absolute.json", jsonable(out))
            print(family, atom, t["bound"], t["scale"], len(t["dual"]), flush=True)
        if out["tests"][family + "/34-p2"]["bound"] >= 2.55:
            # Put all direct Williams intervals back, including the folds.
            ids = [j for j in np.flatnonzero(~no_q)]
            extra = np.empty((len(ids), len(sel)))
            pref.replace(labels[ids], extra, use, "williams")
            trial = pref.optimize(
                np.r_[labels[no_q], labels[ids]],
                np.vstack([y, extra]),
                np.r_[b, scale[ids]],
            )
            if "mix" in trial:
                trial["mix"] = [(int(sel[i]), w) for i, w in trial["mix"]]
            else:
                trial["proof"] = pref.verify(use, trial["dual"], None, "williams")
            out["tests"][family + "/williams"] = trial
            save(ROOT / "absolute.json", jsonable(out))
            print(
                family,
                "direct",
                trial.get("level"),
                trial.get("proof", {}).get("maximum"),
                flush=True,
            )
        del y, use


if __name__ == "__main__":
    study()
