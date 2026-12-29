"""Hold the target fixed and vary the stakes through every distinct regime."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json

from .batch import plain, submit, tests
from .stakes import solve

PARTS = ["".join(map(str,row)) for row in product((7,8),(0,4,6,7,8),(6,8),(7,8))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_stakes")
    earlier = json.loads(Path(__file__).with_name("driftfree.json").read_text())["results"]
    out = {}
    for h in "01":
        v = solve(tuple(map(int,k)),int(h))
        ref = earlier[k+h]["rows"]["4"]
        if [v["target"][key] for key in ("ordinary","fallback","loss")]!=[
                F(ref[key]) for key in ("signed","safe","late")]:
            raise ArithmeticError("fixed stakes")
        out[h] = v
    return plain(dict(flags=[],rows=out))


def review(rows):
    report = {}
    for h in "01":
        tab = [(k,v["rows"][h]) for k,v in rows.items() if k in PARTS]
        report[h] = dict(opposed=sum(bool(v["opposite"]) for k,v in tab),
                       cost=sum(F(v["peak"][0])>0 for k,v in tab),
                       peak=max((F(v["peak"][0]),k,v["peak"][1]) for k,v in tab))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report))


if __name__=="__main__":
    submit("driftstakes",PARTS,["switch-plan.md","driftfree.json","design.py","stakes.py",
           "test_stakes.py"],evaluate,review)
