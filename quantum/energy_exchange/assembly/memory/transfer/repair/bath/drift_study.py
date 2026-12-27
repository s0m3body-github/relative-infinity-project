"""Extrema over complete speed squares, including all launches and both signs."""
from fractions import Fraction as F
import json
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ... import channel as q
from .detector_study import FILES as BASE, D
from . import drift as d

FILES = [*BASE, *(D/f for f in ("detector_study.py", "detector.json", "drift-plan.md",
                                 "drift-push.json", "test_drift.py", "drift.py")),
         f"rip_queue/studies/bath-drift.json", f"rip_queue/recipes/bath-drift-run.json",
         f"rip_queue/recipes/bath-drift-score.json"]
PARTS = ["tests", *("fixed"+str(k) for k in d.SPEEDS),
         *("box"+str(i) for i in range(8, 19)), *("check"+str(i) for i in range(8, 19))]


def check(k):
    # Independently propagate the joint branch. Compare the signed detector sum
    # directly from four conditional matrices with the support formula.
    v, w = d.SPEEDS[43]
    step = F(1, 2**k)
    a = sorted(d.positions(v+step))
    b = sorted(d.positions(w-step))
    op = sum(q.word(s) for s in ("XZ", "ZX", "YY"))
    err = 0.
    for i in range(127):
        x, y = a[i % len(a)], b[17*i % len(b)]
        u = []
        for mask in (0, y, x, x ^ y):
            word, r, _ = d.track(mask)
            u.append(1j**r*q.word(word))
        rho = np.einsum("aij,bij->ab", u, np.conj(u))/64
        err = max(err, abs(np.trace(rho@op).real-d.products([x], [y])[0, 0, 0]/2))
    return dict(error=err, flags=["joint"] if err > 1e-10 else [])


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_drift")
    if part.startswith("check"):
        return check(int(part[5:]))
    if part.startswith("fixed"):
        return d.box(int(part[5:]), F(0))
    return d.box(43, F(1, 2**int(part[3:])))


def review(rows):
    prior = json.loads((D/"detector.json").read_text())["audit"]["table"]
    err = 0.
    for row in rows.values():
        if "centre" in row:
            a, b, c = map(F, row["centre"])
            err = max(err, abs(float(a)-prior[str(row["key"])][0][2]))
            assert b == c == 1
    table = [rows["box"+str(i)] for i in range(8, 19)]
    assert all(F(a["witness"][0]) <= F(b["witness"][0]) for a, b in zip(table, table[1:]))
    return dict(tests=rows["tests"]["tests"], error=err, flags=["ideal"] if err > 1e-10 else [],
                table=[[r[k] for k in ("radius", "vertices", "low", "minimum_return", "union")]
                       for r in table])


if __name__ == "__main__":
    run("bath-drift", PARTS, FILES, evaluate, review)
