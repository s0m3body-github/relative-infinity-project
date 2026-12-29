"""Further records and allowable error."""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .limit import price

HERE = Path(__file__).parent
REFERENCES = json.loads((HERE/"faultfuture.json").read_text())["results"]
WORLDS = json.loads((HERE/"faultrates.json").read_text())["results"]
PARTS = sorted(k for k in REFERENCES if k.startswith("a"))


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.diagnosis.test_limit")
    return plain(price(tuple(F(s) for s in WORLDS[k]["world"]), REFERENCES[k], k == "a0"))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for label, data in rows["a0"]["curves"].items():
        report[label] = dict(loss=[float(F(z)) for z in data["loss"]], setup=float(F(data["setup"])))
    return dict(flags=flags, settings=len(PARTS), tests=rows["tests"]["tests"],
                depths=rows["a0"]["counts"], curves=report,
                finite=sum(rows[k]["saturated"] for k in PARTS),
                pending_length=[k for k in PARTS if not rows[k]["saturated"]])


if __name__ == "__main__":
    submit("faultlimit", PARTS, ["access-plan.md", "rates-plan.md", "parity-plan.md",
               "continuation-plan.md", "limit-plan.md", "route.py", "copy.py", "rates.py",
               "faultrates.json", "continuation.py", "faultfuture.json", "limit.py",
               "test_limit.py"], evaluate, review)
