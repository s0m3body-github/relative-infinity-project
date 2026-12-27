"""Charges for regulated decisions and an exposed deterministic source."""
from fractions import Fraction as F
import json
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..regulation.choice_study import FILES as BASE
from . import tracking as t

D = Path(__file__).parent
FILES = [*BASE, *(D/f for f in ("__init__.py", "protocol.md", "tracking-plan.md", "extensions-push.json",
         "tracking.py", "test_tracking.py", "returns.json", "../regulation/choice_study.py")),
         f"rip_queue/studies/agency-tracking.json", f"rip_queue/recipes/agency-tracking-run.json",
         f"rip_queue/recipes/agency-tracking-score.json"]
PARTS = ["tests", *(f"{b}-{m}" for b in range(1, 9) for m in t.CHANNELS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_tracking", t.choice.__package__+".test_choice")
    b, mode = part.split("-")
    return t.experiment(int(b), mode)


def review(rows):
    flags, cost = [], {}
    old = json.loads((D/"returns.json").read_bytes())["results"]
    for b in range(1, 9):
        for kind, j in (("blind", 0), ("whole", 2), ("copy", 4)):
            if rows[f"{b}-{kind}"]["scores"]["reset"] != old[f"{b}-mix{j}"]["success"]:
                flags.append([b, kind])
        for kind in t.CHANNELS:
            z = rows[f"{b}-{kind}"]
            cost[f"{b}-{kind}"] = dict(probes=z["cost"], ambiguous=z["collision"], scores=z["scores"])
            if F(z["cost"]) > b:
                flags.append(["cost", b, kind])
    return dict(flags=flags, tests=rows["tests"]["tests"], cost=cost)


if __name__ == "__main__":
    run("agency-tracking", PARTS, FILES, evaluate, review)
