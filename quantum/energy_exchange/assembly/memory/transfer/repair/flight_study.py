"""Direct damage, terminal correction and contact-by-contact active repair."""
import json
from math import sin
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .. import handoff as h, dependence as d
from ..handoff_study import SCALE
from . import block as b, flight as f
from .block_study import FILES as BASE, D, ANGLES

FILES = [*BASE, *(D/k for k in ("block_study.py", "block.json", "test_flight.py", "flight.py")),
         *(D.parent/k for k in ("ring.py", "handoff.py", "geometry.py", "dependence.py",
                                 "test_dependence.py", "handoff_study.py", "ring.json")),
         f"rip_queue/studies/repair-flight.json", f"rip_queue/recipes/repair-flight-run.json",
         f"rip_queue/recipes/repair-flight-score.json"]
PARTS = ["tests", "order", *(a+str(n) for n in (11, 12) for a in "XYZ"),
         *("lap"+str(i) for i in range(13)), *("rate"+str(i) for i in range(len(SCALE))),
         *("angle"+str(i) for i in range(len(ANGLES)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_flight", __package__+".test_block",
                     __package__.rsplit(".", 1)[0]+".test_dependence")
    if part == "order":
        def seq(e):
            return [[a for a in e if i in a] for i in range(4)]
        margin = str(h.margin()[0])
        ok = seq(d.EDGES*12) == seq(h.route(laps=12)[0]) and margin == "1/56"
        return dict(edges=f.EDGES, margin=margin, flags=[] if ok else ["route"])
    if part[0] in "XYZ":
        x = f.faults(int(part[1:]), part[0])
        return dict(**x, flags=["fault"] if x["failures"] else [])
    if part.startswith("lap"):
        row = d.locate(int(part[3:]))
        old = json.loads((D.parent/"dependence.json").read_text())["results"][part]
        for k in ("sensitive", "full", "visible"):
            assert row[k] == old[k]
        for k, s in row["subsets"].items():
            assert old["subsets"][k]["axes"] == s["axes"]
        for old_c, new_c in zip(old["changes"], row["changes"]):
            for op, score in old_c.items():
                for k, v in score.items():
                    assert abs(new_c[op][k]-v) < 1e-10
        return row
    if part.startswith("angle"):
        a = ANGLES[int(part[5:])]
        c = b.coherent(a)
        old = json.loads((D/"block.json").read_text())["results"][part]["channel"]
        assert np.allclose(old["ell"], c["ell"], atol=1e-12, rtol=0.)
        r = sin(a/2)**2
        return dict(angle=a, bare=f.dense(np.exp(-1j*a)), active=f.dense(complex(*c["ell"])),
                    twirl=f.scores(f.logical(r)), discard_phase=f.scores((1-c["ell"][0])/2),
                    flags=[])
    r = SCALE[int(part[4:])]
    bare = d.loss(r)
    q = f.logical(r)
    after = {str(n): f.terminal(r, n) for n in (11, 12)}
    def compare(rate):
        return max(abs(a-c) for a, c in zip(f.dense(1-2*rate), f.scores(rate)))
    err = max(compare(r), compare(q), bare["error"], *(v["norm"] for v in after.values()))
    return dict(r=r, q=q, original=bare, terminal=after, active=f.scores(q),
                offset=[f.terminal(r, 12, 3)["bell"], f.terminal(r, 11, 3)["parity"]],
                common={str(c): f.scores((1-c)*q+c*r) for c in (0., .01, .1, .5, 1.)},
                error=err, flags=["score"] if bare["flags"] or err > 1e-10 else [])


def check_common(v):
    # The scheduler serializes both observed scores in a JSON list.
    if tuple(v["common"]["1.0"]) != f.scores(v["r"]):
        raise ValueError("common errors must match the unprotected scores")


def review(rows):
    assert rows["Z11"]["hits"][0] == 142 and rows["Z12"]["hits"] == [160, 80, 80]
    table = []
    for i, r in enumerate(SCALE):
        v = rows["rate"+str(i)]
        x, y = v["terminal"]["12"], v["terminal"]["11"]
        assert v["r"] == r
        check_common(v)
        table.append(dict(r=r, q=v["q"], original=f.scores(r), active=v["active"],
                          final=[x["bell"], y["parity"]], three=x["phase"], kept=x["kept"]))
    return dict(tests=rows["tests"]["tests"], flags=[], table=table,
                locations={str(n): sum(rows[k+str(n)]["locations"] for k in "XYZ")
                           for n in (11, 12)},
                max_error=max(r.get("error", 0.) for r in rows.values()))


if __name__ == "__main__":
    run("repair-flight", PARTS, FILES, evaluate, review)
