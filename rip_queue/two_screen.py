"""Price new events against previous exclusions and test full detector mixtures."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from fractions import Fraction
import numpy as np
from . import (
    packet_study as st,
    packet_exact as pe,
    packet_threshold as pt,
    packet_screen as scan,
)
from . import (
    packet_joint as joint,
    packet_limit as pl,
    packet_forward as pf,
    two_panel as tp,
)
from .data import save, sha
from .g_return import jsonable

FIVE = (46, 96, 98, 99, 102)


def stack(*groups):
    return {
        name: tuple(
            np.concatenate(x) for x in zip(*(g[name] for g in groups), strict=True)
        )
        for name in groups[0]
    }


def individual(data):
    record = {}
    for name, (y, third) in data.items():
        val = y[:, :, 0] / y[:, :, 1]
        ok = abs(st.p.ds.et.signed(st.h.km.ROWS, val)) <= 1
        lo, hi = st.h.adjudication.interval()
        ok[:, 105] = (val[:, 105] >= lo) & (val[:, 105] <= hi)
        hit = ok[:, FIVE].all(axis=1)
        front = ok[:, 0] & ok[:, 13]
        backward = ok[:, 96] & ok[:, 68]
        num = ok[:, st.h.km.ALL].sum(axis=1)
        if name == "34":
            all5, all10, both, min_count = (
                hit.copy(),
                front.copy(),
                backward.copy(),
                num.copy(),
            )
            priced = np.ones(len(ok), bool)
        all5 &= hit
        all10 &= front
        both &= backward
        min_count = np.minimum(min_count, num)
        rec = dict(
            five=hit.sum(), front=front.sum(), both=backward.sum(), max_count=num.max()
        )
        if name in ("34", "36"):
            v = tp.probe(name, y)
            priced &= v > 0
            rec.update(positive=(v > 0).sum(), max_price=v.max())
        record[name] = rec
    record["common"] = dict(
        five=np.flatnonzero(all5),
        front=all10.sum(),
        both=np.flatnonzero(both),
        positive=priced.sum(),
        best=np.flatnonzero(min_count == min_count.max()),
        count=min_count.max(),
    )
    return record


def study(root, extras=()):
    spec, new = tp.read(root)
    if extras:
        new = stack(*[tp.read(d)[1] for d in extras], new)
    results = dict(
        code=sha(__file__),
        inputs=[sha(d / "nominal/manifest.json") for d in (*extras, root)],
        individual=individual(new),
        tests={},
    )
    out = root / "screen.json"
    labels, x, z = scan.build(new)
    prior = json.loads((st.ROOT / "exact.json").read_bytes())["certificates"]["grouped"]
    q = dict(prior["dual"])
    scores = np.array([q.get(k, 0.0) for k in labels]) @ x
    results["prior"] = dict(
        positive=(scores > 0).sum(), best=scores.argmax(), maximum=scores.max()
    )
    print(
        "individual",
        jsonable(results["individual"]["34"]),
        jsonable(results["individual"]["36"]),
        results["prior"],
        flush=True,
    )
    save(out, jsonable(results))
    old, g = joint.original()
    data = stack(pt.library(st.ROOT), new)
    start = len(data["34"][0]) - len(new["34"][0])
    labels, a, b = scan.build(data)
    labels = np.array(labels)
    results["start"] = start
    ang = (b == 0) & np.array(["/105:" not in s for s in labels])
    core = ang & np.array([int(l.split("/")[-1].split(":")[0]) in FIVE for l in labels])
    parents = np.array([l.startswith(("34/", "36/")) for l in labels])
    for key, mask, omit in [
        ("five-parent", core & parents, start),
        ("five-six", core, start),
        ("parent", ang & parents, start),
        ("all", ang, start),
        ("five-packets", core, len(old)),
        ("packets", ang, len(old)),
    ]:
        r = scan.game(labels[mask], a[mask, omit:])
        if r["upper"] < 0:
            r["exact"] = pe.verify(data, r["dual"], omit=omit)
        r["omit"] = omit
        results["tests"][key] = r
        print(key, r["lower"], r["upper"], len(r["dual"]), flush=True)
        save(out, jsonable(results))
    for n in ("34", "36"):
        for family, omit in [("new", start), ("packets", len(old))]:
            try:
                r = pf.compute(
                    labels, a[:, omit:], n, data[n][0][omit:], [96, 98, 99, 102], 46
                )
                results["tests"][family + "-floor-" + n] = r
                print(family, n, "minimum", r["bound"], flush=True)
            except ValueError as ex:
                if str(ex) != "Missing feasible seed":
                    raise
                print(family, n, str(ex), flush=True)
    ix = ang | (b != 0)
    for k, groups in [("grouped", g), ("independent", None)]:
        r = pl.solve(labels[ix], a[ix], b[ix], data, groups)
        t = r.get("minimum", r)
        r["exact"] = pe.verify(data, t["dual"], groups=groups)
        print(
            k, r["upper"], r["exact"].get("minimum_lower"), len(t["dual"]), flush=True
        )
        results["tests"][k] = r
        save(out, jsonable(results))


if __name__ == "__main__":
    study(tp.tr.ROOT)
