"""Decompose the finite change of a count ratio without linearizing it."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import two_joint as tj, packet_exact as pe
from .data import save, sha
from .g_return import jsonable


def decompose(mix, nominal, folded):
    idx, weights, kinds, events = zip(*mix, strict=True)
    y = nominal[list(idx)]
    z = folded[list(idx)]
    w = np.array(weights)
    n0, d0 = w @ y
    n1, d1 = w @ z
    diff = z - y
    dn = w * diff[:, 0] / d1
    dd = -w * diff[:, 1] * (n0 / d0) / d1
    part = dn + dd
    np.testing.assert_allclose(part.sum(), n1 / d1 - n0 / d0, rtol=0, atol=1e-12)
    return dict(
        nominal=n0 / d0,
        folded=n1 / d1,
        difference=part.sum(),
        numerator=dn.sum(),
        denominator=dd.sum(),
        absolute=sum(abs(part)),
        by_kind={k: part[np.array(kinds) == k].sum() for k in sorted(set(kinds))},
        terms=sorted(zip(idx, part, dn, dd, strict=True), key=lambda v: -abs(v[1])),
    )


def study(root=tj.ROOT):
    data, _ = tj.inputs(root)
    cases = json.loads((root / "confirm.json").read_bytes())["tests"]
    out = dict(code=sha(__file__), source=sha(root / "confirm.json"), tests={}, rows={})
    for key, case in cases.items():
        out["rows"][key] = rec = {}
        for f in tj.FOLDS:
            n = f.split("-")[0]
            rec[f] = {}
            for j in tj.st.h.km.ALL:
                r = decompose(case["mix"], data[n][0][:, j], data[f][0][:, j])
                rec[f][str(j)] = r
                scores = case["results"]["widths"][f]["merged"]
                np.testing.assert_allclose(
                    [r["nominal"], r["folded"]],
                    [case["scores"][n]["prediction"][j], scores["prediction"][j]],
                    rtol=0,
                    atol=1e-9,
                )
    save(root / "drift.json", jsonable(out))
    labels, a, b = tj.system(data)
    spaces = np.array([s.split("/")[0] for s in labels])
    base = ~np.isin(spaces, tj.FOLDS[:2]) & (np.char.find(labels, "/105:") < 0)
    nominal = np.isin(spaces, [*tj.scan.NAMES, *tj.FOLDS[2:]])
    for tag, mask in [("angular-25", base & nominal), ("full-25", base)]:
        r = tj.pl.solve(labels[mask], a[mask], b[mask], data)
        t = r.get("minimum", r)
        r["exact"] = pe.verify({k: v[:2] for k, v in data.items()}, t["dual"])
        print(tag, r["exact"].get("minimum_lower"), len(t["dual"]), flush=True)
        out["tests"][tag] = r
        save(root / "drift.json", jsonable(out))


if __name__ == "__main__":
    study()
