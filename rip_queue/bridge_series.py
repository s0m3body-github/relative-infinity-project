"""Combine the independent f-count solves with the matched f=0,4,7 controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import bridge_ladder as a, bridge_compare as c
from .data import save, sha
from .g_return import jsonable

ROOT = c.ROOT


def study():
    filename = ROOT / "compare.json"
    old = c.read(filename)
    out = dict(code=sha(__file__), source=sha(filename), series={}, inputs={})
    for k, i in a.plan():
        path = ROOT / "ladder" / f"{k}-{i}.json"
        r = c.read(path)
        if (
            tuple(r["counts"]) != a.config(k, i).counts
            or r["code"] != sha(a.__file__)
            or r["defect"] > 2.0e-6
        ):
            raise ValueError("Invalid f series")
        z = dict(
            labels=np.array([v[:2] for v in r["columns"]]),
            visible=np.array(r["visible"]),
            orbitals=np.array(r["orbitals"]),
            start=np.array([[complex(*x) for x in v[2]] for v in r["columns"]]).T,
        )
        t = c.branch(z, 6)
        out["inputs"][path.name] = dict(
            sha=sha(path),
            q=t["direct"],
            defect=r["defect"],
            open=t["open"],
            methods=r["methods"],
        )
    for k, end, control in [("L", "A", "low"), ("B", "H", "high")]:
        q = {
            0: old["rows"]["6"][k]["direct"],
            4: old["checks"][control]["direct"],
            7: old["rows"]["6"][end]["direct"],
        }
        q.update(
            {i: out["inputs"][f"{k}-{i}.json"]["q"] for x, i in a.plan() if x == k}
        )
        v = np.array([q[j] for j in range(11)])
        diff = np.diff(v)
        out["series"][k] = dict(
            q=v, increments=diff, changes=int(np.sum(diff[1:] * diff[:-1] < 0))
        )
        print(k, [round(x, 8) for x in v], out["series"][k]["changes"])
    save(ROOT / "series.json", jsonable(out))


if __name__ == "__main__":
    study()
