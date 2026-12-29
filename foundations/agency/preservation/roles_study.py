"""Synthesis of the two state tables and a continuous upper bound on identical roles."""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .line import worlds
from .roles import assess

PARTS = sorted(worlds())
OLD = json.loads(Path(__file__).with_name("keepsign.json").read_text())["results"]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.preservation.test_roles")
    z = assess(worlds()[k])
    if z["joint"] != F(OLD[k]["optimum"]):
        z["flags"].append("original")
    if k != "a0":
        for v in z["circuits"]:
            del v["table"]
    return plain(z)


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    cols = ("joint", "symmetric", "identical_thresholds", "both_individual", "one_individual")
    if F(rows["a0"]["joint"]) <= F(rows["a0"]["symmetric"]):
        flags.append("forecast")
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS),
                reference={s: float(F(rows["a0"][s])) for s in cols},
                strict={s: sum(F(rows[k]["joint"]) > F(rows[k][s]) for k in PARTS)
                        for s in cols[1:]})


if __name__ == "__main__":
    submit("keeproles", PARTS, ["keepsign.json", "roles-plan.md", "roles.py", "test_roles.py",
                               "../diagnosis/limit.py", "../diagnosis/cell.py"], evaluate, review)
