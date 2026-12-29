"""Replay stored first-report cells and the weak-signal continuations."""
from fractions import Fraction as F
import json
from pathlib import Path

from .batch import plain, submit, tests
from .cell import build

HERE = Path(__file__).parent
PREVIOUS = json.loads((HERE/"faultlimit.json").read_text())["results"]
WORLDS = json.loads((HERE/"faultrates.json").read_text())["results"]
PARTS = sorted(k for k in PREVIOUS if k.startswith("a"))


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_cell")
    return plain(build(tuple(F(x) for x in WORLDS[k]["world"]),
                       PREVIOUS[k]["counts"], k == "a2", k == "a0"))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    clocks = {k: rows[k]["codes"] for k in PARTS}
    unequal = [[k, i] for k, entries in clocks.items() for i, entry in enumerate(entries)
               if entry["lower"] != entry["upper"]]
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS),
                words=256*sum(map(len, clocks.values())), unequal=unequal,
                pending=[k for k in PARTS if not rows[k]["covered"]],
                example=[v["states"] for v in clocks["a0"]],
                weak=[v["states"][-1] for v in clocks["a2"]])


if __name__ == "__main__":
    submit("faultcell", PARTS, ["access-plan.md", "rates-plan.md", "parity-plan.md",
               "continuation-plan.md", "limit-plan.md", "cell-plan.md", "route.py", "copy.py",
               "rates.py", "faultrates.json", "continuation.py", "faultlimit.json", "limit.py",
               "cell.py", "test_cell.py"], evaluate, review)
