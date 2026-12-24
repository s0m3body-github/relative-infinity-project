"""Find the shortest angular conflicts and stress the five-angle recovery."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import (
    packet_study as st,
    packet_exact as pe,
    packet_bound as pb,
    packet_screen as scan,
)
from . import two_screen as test, two_panel as tp, two_source as ts
from .data import save, sha
from .g_return import jsonable


def subset(labels, a):
    def run(x):
        idx = np.isin(labels, x)
        return scan.game(labels[idx], a[idx])

    t = run(labels)
    if t["upper"] >= 0:
        return t
    for key, w in sorted(t["dual"], key=lambda t: t[1]):
        choices = [l for l, w in t["dual"] if l != key]
        if choices:
            q = run(choices)
            if q["upper"] < 0:
                t = q
    return t


def study(root=tp.tr.ROOT):
    spec, data = tp.read(root)
    labels, a, b = scan.build(data)
    labels = np.array(labels)
    rows = np.array([int(l.split("/")[-1].split(":")[0]) for l in labels])
    base = (b == 0) & (rows != 105)
    five = base & np.isin(rows, test.FIVE)
    report = dict(
        code=sha(__file__), source=sha(root / "nominal/manifest.json"), tests={}
    )

    def add(key, t):
        report["tests"][key] = t
        print(
            key,
            t.get("bound", t.get("lower")),
            t.get("upper"),
            len(t["dual"]),
            flush=True,
        )
        save(root / "angles.json", jsonable(report))

    def probe(key, ix):
        t = subset(labels[ix], a[ix])
        if t["upper"] < 0:
            t["proof"] = pe.verify(data, t["dual"])
            print([l for l, w in t["dual"]], flush=True)
        add(key, t)
        return t

    for n in ("34", "36"):
        one = base & np.char.startswith(labels, n + "/")
        angle = five & one
        seed = probe(n + "-five", angle)
        for i in [0, 13, 68, 66]:
            y = data[n][0][:, i]
            r = pb.optimum(
                labels[angle], a[angle], b[angle], y, 1, [i for i, w in seed["trial"]]
            )
            r.pop("scale")
            r["bound"] = pb.ceiling(data, r["dual"], y, 1)
            add(n + "-max-" + str(i), r)
        probe(n + "-full", one)
        probe(n + "-shape", one & np.isin(rows, [*range(59, 69), *range(96, 105)]))
        probe(n + "-no-population", one & (rows != 46))
    pairs = [ts.PAIRS[int(i)] for i in spec[:, 0]]
    exc, arc, x, y, spin = ts.LAWS[spec[:, 1].astype(int)].T
    turn = np.array([v[2] for v in pairs])
    angle = np.array([v[1].angle for v in pairs])
    for key, mask in [
        ("straight", arc == 0),
        ("arc", arc == 1),
        ("common-energy", exc == 0),
        ("split-energy", exc == 1),
        ("no-turn", turn == 0),
        ("turned", turn != 0),
        ("dipole", angle == 1),
        ("perpendicular", angle == 4),
        ("shared-spin", spin == 0),
        ("singlet", spin == 1),
        ("triplet", spin == 2),
    ]:
        t = scan.game(labels[five], a[five][:, mask])
        t["count"] = mask.sum()
        t["trial"] = [(np.flatnonzero(mask)[j], w) for j, w in t["trial"]]
        if t["upper"] < 0:
            t["proof"] = pe.verify(
                {k: (u[mask], v[mask]) for k, (u, v) in data.items()}, t["dual"]
            )
        add(key, t)
    for tag, ix in [
        ("front", [0, 13]),
        ("back", [68]),
        ("protect", [15, 68, 0, 13]),
        ("full-shape", range(96, 105)),
    ]:
        probe(tag, five | (base & np.isin(rows, list(ix))))


if __name__ == "__main__":
    study()
