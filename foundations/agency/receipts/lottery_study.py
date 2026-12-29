"""Test one explicit lottery and remove the unbounded-price search gap."""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .lottery import fixed, common, control
from .front_study import PARTS


DATA = json.loads(Path(__file__).with_name("receiptsides.json").read_text())["results"]


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_lottery",
                     "foundations.agency.receipts.test_sides")
    hits, gaps, flags = [], [], []
    for z in DATA[k]["pieces"]:
        if "witness" in z:
            hits.append(fixed(k,z["witness"]))
        elif "exclude" not in z:
            price = common(k,*map(F,z["ends"]))
            gaps.append((z["ends"],price))
            if price is None:
                flags.append("unbounded")
    return plain(dict(flags=flags, hits=hits, gaps=gaps))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    bits = {}
    for k in PARTS:
        if rows[k]["hits"]:
            cost = min((z["bits"] for z in rows[k]["hits"] if z),default="open")
            bits.setdefault(str(cost),[]).append(k)
    return plain(dict(flags=flags, tests=rows["tests"]["tests"], bits=bits,
                      bounds=sum(len(rows[k]["gaps"]) for k in PARTS),
                      price=common("361201",F(27,37),F(3,4)),
                      examples={x:control(x) for x in (F(1,3),F(1,2),F(3,8))}))


if __name__ == "__main__":
    submit("receiptmix", PARTS, ["use-plan.md", "bridge.py", "use.py", "price-plan.md",
           "price.py", "receiptprice.json", "survival-plan.md", "front.py",
           "front_study.py", "sides-plan.md", "sides.py", "test_sides.py",
           "receiptsides.json", "mixture-plan.md", "lottery.py", "test_lottery.py"],
           evaluate, review)
