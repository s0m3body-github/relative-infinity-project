"""Isolated service versus a local record of a distant request."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.present.capacity import allocate, frontier, masked, priority, tv

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "test_capacity.py")),
         "simulator/present/__init__.py", "simulator/present/capacity.py",
         f"rip_queue/studies/present-capacity.json", f"rip_queue/recipes/present-capacity-run.json",
         f"rip_queue/recipes/present-capacity-score.json"]
PARTS = ["tests", "reference", *("n"+str(i) for i in range(1, 33))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_capacity")
    if part == "reference":
        rows = [dict(request=xy, owner=c, causal=causal, **allocate(xy, c, 1, causal))
                for xy in product(range(2), repeat=2) for c in range(2)
                for causal in (False, True)]
        flags = []
        for causal, i, fixed in product((False, True), range(2), range(2)):
            samples = [[(r["owner"], r["early"][i], r["reply"]) for r in rows
                        if r["causal"] == causal and r["request"][i] == fixed
                        and r["request"][1-i] == remote] for remote in range(2)]
            if tv(*samples):
                flags.append("early change")
        return dict(cases=rows, masked=masked(), flags=flags)
    n = int(part[1:])
    report = frontier(n)
    expected = [min(n, n//2+d) for d in range(n+1)]
    flags = [] if report["worst"] == expected else ["tradeoff"]
    report["best_priority"] = str(min(priority(F(i, n)).leak for i in range(n+1)))
    return dict(**report, flags=flags)


def review(rows):
    return dict(tests=rows["tests"]["tests"], tested=sum(r.get("tested", 0) for r in rows.values()),
                nominal=rows["n16"], masked=rows["reference"]["masked"],
                flags=[] if all(rows["n"+str(n)]["tested"] == (n+1)**3*(n+2)//2
                                for n in range(1, 33)) else ["grid"])


if __name__ == "__main__":
    run("present-capacity", PARTS, FILES, evaluate, review)
