"""Can a compressed decision serve an unknown number of further observations?"""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .continuation import study

RECORDS = json.loads(Path(__file__).with_name("faultrates.json").read_text())["results"]
PARTS = sorted(k for k in RECORDS if k.startswith("a"))


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_continuation")
    row = RECORDS[k]
    result = study(tuple(F(v) for v in row["world"]))
    flags = []
    sizes = result["counts"]
    if sorted(sizes) != sizes or sizes[0] != 2 or sizes[-1] > result["distinct"]:
        flags.append("count")
    if result["single"] != F(row["accuracy"]):
        flags.append("reference")
    if any((sizes[1] > 2) != (result[key]["loss"] > 0) for key in ("complete", "optional")):
        flags.append("gap")
    if k != "a0":
        del result["witnesses"]
    return plain(dict(flags=flags, **result))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for k in ("a0", "a1", "a2"):
        r = rows[k]
        report[k] = dict(counts=r["counts"], distinct=r["distinct"], sizes=r["sizes"],
                         scores={s: {f: float(F(v)) for f, v in r[s].items()}
                                 for s in ("complete", "optional")})
    return dict(flags=flags, tests=rows["tests"]["tests"], settings=len(PARTS),
                examples=report, strict=sum(rows[k]["counts"][1] > 2 for k in PARTS),
                saturated=sum(rows[k]["counts"][-1] == rows[k]["distinct"] for k in PARTS))


if __name__ == "__main__":
    submit("faultfuture", PARTS, ["access-plan.md", "rates-plan.md", "parity-plan.md",
               "continuation-plan.md", "route.py", "copy.py", "rates.py", "faultrates.json",
               "continuation.py", "test_continuation.py"], evaluate, review)
