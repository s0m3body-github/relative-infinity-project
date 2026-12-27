"""Audit every possible whole-period check schedule including resource costs."""
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .segment_study import FILES as BASE, D
from .flight_study import SCALE
from . import schedule as s

FILES = [*BASE, *(D/f for f in ("segment_study.py", "segment.json", "schedule.py",
                                 "test_schedule.py")),
         f"rip_queue/studies/repair-schedule.json", f"rip_queue/recipes/repair-schedule-run.json",
         f"rip_queue/recipes/repair-schedule-score.json"]
PARTS = ["tests", *(a+str(i) for a in "FP" for i in range(len(SCALE)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_schedule")
    rows = json.loads((D/"segment.json").read_text())["results"]
    i = int(part[1:])
    start = int(part[0] == "P")
    data = s.experiment(start, SCALE[i], rows)
    old = json.loads((D/"flight.json").read_text())["audit"]["table"][i]
    err = max(abs(data["grid"][0]["best"]["exact"]-old["final"][start]),
              abs(data["optimum"]["exact"]-data["vs_active"]-old["active"][start]),
              abs(data["optimum"]["exact"]-data["vs_bare"]-old["original"][start]))
    return dict(**data, error=err, flags=["earlier"] if err > 1e-10 else [])


def review(rows):
    def item(a, i):
        z = rows[a+str(i)]
        return dict(r=SCALE[i], optimum=z["optimum"], worse=z["worse"],
                    vs_active=z["vs_active"], vs_bare=z["vs_bare"],
                    even_gap=max(v["gain"] for v in z["grid"]),
                    bias=z["bias"]["naive"]-z["bias"]["exact"])
    return dict(flags=[], tests=rows["tests"]["tests"],
                error=max(r.get("error", 0.) for r in rows.values()),
                scores={a: [item(a, i) for i in range(len(SCALE))] for a in "FP"})


if __name__ == "__main__":
    run("repair-schedule", PARTS, FILES, evaluate, review)
