"""Independent challenge to both the adaptive and fixed comparisons at issue."""
from fractions import Fraction as F
import json
from pathlib import Path

from .batch import plain, submit, tests
from .order import scores

ARCHIVE = json.loads(Path(__file__).with_name("faultpath.json").read_text())
PARTS = sorted(k for k in ARCHIVE["results"] if k != "tests")


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_order")
    old = ARCHIVE["results"][k]
    params = old["mode"], F(old["u"]), F(old["prior"])
    flags, adverse, rows = [], [], {}
    for h in range(3, 7):
        row = old["data"][str(h)]
        ends = scores(*params, (0, h-1))
        all_slots = scores(*params, tuple(range(h)))
        if ends["adaptive"] != F(row["edges"]) or all_slots["positive"] != F(row["fixed"]):
            flags.append(["issued", h])
        if all_slots["adaptive"] != F(row["adaptive"]):
            flags.append(["control", h])
        if any(all_slots[s] < ends[s] for s in ("positive", "fixed", "adaptive")):
            flags.append(["matched", h])
        for z in (ends, all_slots):
            if not z["adaptive"] >= z["fixed"] >= z["positive"] >= max(params[2], 1-params[2]):
                flags.append(["within", h])
        if ends["adaptive"] > all_slots["positive"]:
            adverse.append(["order", h])
        rows[h] = dict(ends=ends, all=all_slots)
    if adverse != old["flags"]:
        flags.append("missing adverse")
    return plain(dict(flags=flags, adverse=adverse, data=rows))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    adverse = []
    strict = []
    improve = []
    for k in PARTS:
        for h, row in rows[k]["data"].items():
            end = row["ends"]
            full = row["all"]
            if F(end["adaptive"]) > F(full["positive"]):
                adverse.append([k, h])
            if F(end["adaptive"]) > F(full["fixed"]):
                strict.append([k, h])
            if F(full["adaptive"]) > F(full["fixed"]):
                improve.append([k, h])
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS),
                issued=adverse, vs_best_fixed=strict, benefit_of_feedback=len(improve),
                sample=rows["j13"]["data"]["3"])


if __name__ == "__main__":
    submit("faultorder", PARTS, ["rates-plan.md", "access-plan.md", "order.py", "test_order.py",
                               "faultpath.json"], evaluate, review)
