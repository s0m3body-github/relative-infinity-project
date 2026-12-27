"""Recurrence on the original contact order. A retained spin and independent renewals."""
from pathlib import Path
import json
from math import pi
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ... import dependence as old, handoff as h
from ..flight_study import SCALE, FILES as BASE
from . import cycle as c

D = Path(__file__).parent
FILES = [*BASE, *(D/f for f in ("__init__.py", "protocol.md", "plan-push.json",
                                 "test_cycle.py", "cycle.py")),
         *(D.parent/f for f in ("flight_study.py", "flight.json", "store.json", "witness.json")),
         f"rip_queue/studies/bath-cycle.json", f"rip_queue/recipes/bath-cycle-run.json",
         f"rip_queue/recipes/bath-cycle-score.json"]
RATES = (*SCALE, .5)
RENEW = (0., .001, .01, .1, .5, 1.)
ANGLES = (0., .01, .05, .2, .5, pi/2, pi)
PARTS = ["tests", "order", *("delay"+str(i) for i in range(1, 13)),
         *("slot"+str(i) for i in range(26)), *("old"+str(i) for i in range(9))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_cycle", __package__.rsplit(".", 1)[0]+".test_flight")
    if part == "order":
        rows = {str(i)+a: c.path(i, a) for i in range(4) for a in "XYZ"}
        assert h.route(laps=12)[0] == c.EDGES*12
        err = max(v["error"] for v in rows.values())
        return dict(rows=rows, error=err, margin=str(h.margin()[0]),
                    flags=["dense"] if err > 1e-10 else [])
    if part.startswith("old"):
        i = int(part[3:])
        r = SCALE[i]
        baseline = old.loss(r)
        prev = json.loads((D.parent/"flight.json").read_text())["audit"]["table"][i]
        err = max(abs(a-b) for a, b in zip(prev["original"], c.locked(r, 12)))
        return dict(**{k: v for k, v in baseline.items() if k not in ("error", "flags")},
                    error=max(baseline["error"], err), flags=baseline["flags"])
    if part.startswith("delay"):
        d = int(part[5:])
        rows = [[c.scores(r, d, x) for x in RENEW] for r in RATES]
        err = max(abs(a-b) for r, row in zip(RATES, rows)
                  for i, t in ((0, d), (-1, 12)) for a, b in zip(row[i], c.locked(r, t)))
        return dict(counts=c.counts(d), grid=rows, error=err, flags=[])
    slot = int(part[4:])
    data, errs = zip(*(c.paired(slot+26*k) for k in range(6)))
    angles = {a: [c.amplitudes(slot, u, a) for u in ANGLES] for a in "XYZ"}
    return dict(contacts=c.SLOTS[slot], paired=data, rotation=angles, error=max(errs), flags=[])


def review(rows):
    err = max(r.get("error", 0.) for r in rows.values())
    slots = [rows["slot"+str(i)] for i in range(26)]
    return dict(tests=rows["tests"]["tests"], rates=RATES, renew=RENEW, angles=ANGLES,
                error=err, flags=["discrepancy"] if err > 1e-10 else [],
                counts=[rows["delay"+str(i)]["counts"] for i in range(1, 13)],
                minimum_whole=min(v for r in slots for p in r["paired"] for v in p.values()),
                weakest={a: [min((r["rotation"][a][i][0], j) for j, r in enumerate(slots))
                            for i in range(len(ANGLES))] for a in "XYZ"})


if __name__ == "__main__":
    run("bath-cycle", PARTS, FILES, evaluate, review)
