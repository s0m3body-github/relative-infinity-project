"""Certify a no-sacrifice constraint, including randomization before birth."""
import json
from fractions import Fraction as F
from pathlib import Path

from .batch import plain, submit, tests
from .front import survival, interval
from .use import BASE


DATA = json.loads(Path(__file__).with_name("receiptprice.json").read_text())["results"]
TASKS = {}
for k, data in DATA.items():
    if k == "tests":
        continue
    for h, p, copy, trusted in BASE:
        z = data["records"].get(str((1,h,p,copy,trusted)))
        if z and z["wins"]:
            tag = k+str(h)+str(p.denominator)+str(int(copy))+str(int(trusted))
            TASKS[tag] = (tuple(map(int, k)),h,p,copy,trusted,F(z["peak"][0]))
PARTS = sorted(TASKS)


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.receipts.test_front",
                     "foundations.agency.receipts.test_price")
    z = survival(*TASKS[k])
    flags = []
    gain = z["learn"][0][1]-z["skip"][0][1]
    if not 0 <= z["high"] <= z["low"] <= gain or z["on_bill"] < 0:
        flags.append("bounds")
    return plain(dict(flags=flags, settings=TASKS[k], gain=gain, **z))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for key in ("high","low","on_bill"):
        report[key] = dict(positive=[k for k in PARTS if F(rows[k][key]) > 0],
                           full=[k for k in PARTS if rows[k][key] == rows[k]["gain"]])
    if len(PARTS) != 43:
        flags.append("missing")
    return plain(dict(flags=flags, tests=rows["tests"]["tests"], report=report,
                      primary=interval(), absolute=float(F(rows["241200"]["birth_gain"]))))


if __name__ == "__main__":
    submit("receiptfront", PARTS, ["use-plan.md", "bridge.py", "use.py", "price-plan.md",
           "test_price.py", "price.py", "receiptprice.json", "survival-plan.md",
           "front.py", "test_front.py"], evaluate, review)
