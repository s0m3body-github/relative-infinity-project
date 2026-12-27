"""Audit the recurrence and the failed short-time prediction by independent amplitudes."""
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .cycle_study import FILES as BASE, D
from . import order as o

FILES = [*BASE, *(D/f for f in ("cycle_study.py", "cycle.json", "order-plan.md", "order-push.json",
                                 "test_order.py", "order.py")),
         f"rip_queue/studies/bath-order.json", f"rip_queue/recipes/bath-order-run.json",
         f"rip_queue/recipes/bath-order-score.json"]
PARTS = ["tests", *("repeat"+str(i) for i in range(1, 25)), *("old"+str(i) for i in range(26))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_order")
    if part.startswith("old"):
        row = o.first_attempt(int(part[3:]))
    else:
        row = o.verify(int(part[6:]))
    return dict(**row, flags=["amplitudes"] if row["error"] > 1e-10 else [])


def review(rows):
    old = json.loads((D/"cycle.json").read_text())
    assert old["flags"]["review"] and len(old["flags"]["tests"]) == 2
    table = [rows["repeat"+str(i)] for i in range(1, 25)]
    return dict(tests=rows["tests"]["tests"], periods=table,
                input_changed=sum(v.get("input_changed", 0) for v in rows.values()),
                whole_changed=sum(v.get("whole_changed", 0) for v in rows.values()),
                error=max(v.get("error", 0.) for v in rows.values()), flags=[])


if __name__ == "__main__":
    run("bath-order", PARTS, FILES, evaluate, review)
