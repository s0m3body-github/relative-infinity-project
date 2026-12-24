"""Restore disputed totals and diagnose the A7 transfer on the earlier calibration."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import radial_replacement as u
from .data import save, sha
from .g_return import jsonable

r, ROOT = u.r, u.ROOT


def retain(labels, omit):
    start = tuple(f"atom-A7/{i}:" for i in omit)
    return u.corner(labels, "seven") & np.array(
        ["/105:" not in x and not x.startswith(start) for x in labels]
    )


def study():
    r.verify("restore")
    data, l, a, q, seed = u.system()
    path = ROOT / "restore.json"
    t = r.rec.read(ROOT / "transfer.json")["tests"]["panel"]
    names = [x for x in l if not x.startswith(("atom-H4/", "atom-A7/"))]
    if len(names) != 4108:
        raise ValueError("Wrong number of checks")
    checked = u.b.exact.feasible(data, dict(t, labels=names))
    values = {}
    ids, mass = zip(*t["trial"])
    for label in names:
        if "/105:lower" in label:
            key = label.split("/")[0]
            y = np.array(mass) @ data[key][0][list(ids), 105]
            values[key] = y[0] / y[1]
    if len(values) != 26:
        raise ArithmeticError("Wrong number of totals")
    print(
        "restored",
        checked["count"],
        min(values.values()),
        max(values.values()),
        flush=True,
    )
    seed.update(ids)
    out = dict(
        code=sha(__file__),
        freeze=sha(ROOT / "restore.sha256"),
        totals=values,
        exact=checked,
        tests={},
    )
    save(path, jsonable(out))
    if "trial" in r.rec.read(ROOT / "replacement.json")["tests"]["seven/1718/absent"]:
        return
    passed = False
    for omit in ((0,), (34,), (65,), (0, 34, 65)):
        if len(omit) > 1 and passed:
            break
        mask = retain(l, omit)
        if mask.sum() != 2 * (2028 - len(omit)):
            raise ValueError("Wrong selection")
        t = out["tests"][str(omit)] = u.fit(data, l[mask], a[mask], q[mask], seed)
        passed = passed or "trial" in t
        print(
            omit,
            t["count"],
            len(t.get("trial", [])),
            t.get("scores", {}).get("atom-A7", {}).get("missed"),
            flush=True,
        )
        save(path, jsonable(out))


if __name__ == "__main__":
    study()
