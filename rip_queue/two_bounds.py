"""Sharp one-sided, absolute 10-degree and 40-degree ratio consequences."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from fractions import Fraction
import numpy as np
from . import (
    packet_study as st,
    packet_exact as pe,
    packet_bound as pb,
    packet_screen as scan,
)
from . import two_panel as tp
from .data import save, sha
from .g_return import jsonable


def limit(data, labels, a, select, target):
    point, side = target.split(":")
    name, i = point.split("/")
    y = data[name][0][:, int(i)]
    sign = 1 if side == "lower" else -1
    keep = np.isin(labels, select)
    seed = scan.game(labels[keep], a[keep])
    if seed["lower"] <= 0:
        raise ValueError("No feasible seed")
    t = pb.optimum(
        labels[keep],
        a[keep],
        np.zeros(keep.sum()),
        y,
        sign,
        [i for i, w in seed["trial"]],
    )
    t.pop("scale")
    t["target"] = target
    t["row"] = st.h.km.ROWS[int(i)]
    t["bound"] = pb.ceiling(data, t["dual"], y, sign)
    m = sign * pe.integer(y[:, 0]) * pe.Q**2
    for key, w in t["dual"]:
        k, s = key.split(":")
        src, idx = k.split("/")
        idx = int(idx)
        if key not in select or w <= 0:
            raise ValueError("Bad witness")
        m += pe.integer(w) * pe.pair(data[src][0][:, idx], st.h.km.ROWS[idx][s], s)
    den = pe.integer(y[:, 1]) * pe.Q**2
    if min(den) <= 0:
        raise ValueError("Invalid yield")
    top = 0
    for j in range(len(den)):
        if m[j] * den[top] > m[top] * den[j]:
            top = j
    exact = Fraction(sign * m[top], den[top])
    t["exact"] = str(exact)
    if abs(float(exact) - t["estimate"]) > 1e-8:
        raise ArithmeticError("Loose upper bound")
    return t


def study(root=tp.tr.ROOT):
    spec, data = tp.read(root)
    labels, a, _ = scan.build(data)
    labels = np.array(labels)
    report = dict(code=sha(__file__), source=sha(root / "angles.json"), tests={})
    prior = json.loads((root / "angles.json").read_bytes())["tests"]
    for k, j in [
        ("34-full", 0),
        ("34-full", 61),
        ("36-full", 0),
        ("36-full", 61),
        ("36-no-population", 0),
        ("protect", 13),
        ("protect", 68),
    ]:
        keys = [key for key, w in prior[k]["dual"]]
        (target,) = [s for s in keys if s.split("/")[1].startswith(str(j) + ":")]
        t = limit(data, labels, a, [v for v in keys if v != target], target)
        report["tests"][k + "-" + str(j)] = t
        print(k, target, t["bound"], t["row"]["lower"], t["row"]["upper"], flush=True)
    for n in ("34", "36"):
        for j in (0, 13):
            keys = [
                v
                for v in labels
                if v.startswith(n + "/")
                and int(v.split("/")[-1].split(":")[0])
                in (*range(59, 69), *range(96, 105))
            ]
            t = limit(data, labels, a, keys, n + "/" + str(j) + ":lower")
            report["tests"][n + "-all-ratios-" + str(j)] = t
            print(n, j, t["bound"], flush=True)
    save(root / "bounds.json", jsonable(report))


if __name__ == "__main__":
    study()
