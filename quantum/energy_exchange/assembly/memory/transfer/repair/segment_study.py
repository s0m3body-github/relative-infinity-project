"""Cross-check sign polynomials for every time interval and measured component."""
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .flight_study import FILES as BASE, D
from . import segment as s

FILES = [*BASE, *(D/f for f in ("flight_study.py", "flight.json", "schedule-plan.md",
                                 "schedule-push.json", "segment.py", "test_segment.py")),
         f"rip_queue/studies/repair-segment.json", f"rip_queue/recipes/repair-segment-run.json",
         f"rip_queue/recipes/repair-segment-score.json"]
PARTS = ["tests", *(axis+str(n) for n in range(1, 13) for axis in "XYZ")]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_segment")
    end = int(part[1:])
    return dict(pieces=[s.record(j, end, part[0]) for j in range(end)], flags=[])


def review(rows):
    old = json.loads((D/"flight.json").read_text())["audit"]["table"]
    err = 0.
    for r in old:
        def mean(axis, start):
            p = rows[axis+"12"]["pieces"][start]
            return sum(c*(1-2*r["r"])**int(k) for k, c in p["coeff"].items())/p["den"]
        bell = (1+sum(mean(a, 0) for a in "XYZ"))/4
        parity = (1+mean("X", 1))/2
        err = max(err, abs(bell-r["final"][0]), abs(parity-r["final"][1]))
    data = [v for k, r in rows.items() if k != "tests" for v in r["pieces"]]
    return dict(count=len(data), max_m=max(r["m"] for r in data), error=err,
                flags=["terminal"] if err > 1e-10 else [], tests=rows["tests"]["tests"])


if __name__ == "__main__":
    run("repair-segment", PARTS, FILES, evaluate, review)
