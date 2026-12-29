"""Resolve the inconclusive comparisons and benchmark the two-sided exit rule."""
import json
from fractions import Fraction as F
from pathlib import Path
from .front import forward
from .batch import plain, submit, tests
from .scale_study import PARTS as FULL


def archive(name):
    return json.loads(Path(__file__).with_name(name+".json").read_text())["results"]


GRID = archive("motorscale")
PARTS = [k for k in FULL if GRID[k]["fixed"]<=400]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_front","foundations.agency.actuator.test_scale")
    j,size = int(k[0]),int(k[1:])
    row = GRID[k]
    n = row["fixed"]
    stop = row["passage"]["slots"]
    prob = forward(j,size,max(n,stop))
    if size<=12:
        old = archive("motorchain")[k[0]+"8"+k[1:]]["homogeneous"]["values"]
        if any(prob[i]!=F(old[str(i)]) for i in range(min(16,max(prob))+1)):
            raise ArithmeticError("all-action challenge")
    first = min(t for t,x in prob.items() if x>=F(9,10))
    if first>min(n,stop):
        raise ArithmeticError("deadline")
    return plain(dict(flags=[],fixed=n,exit=stop,minimum=first,before=prob[first-1],
                      at=prob[first],at_fixed=prob[n],at_exit=prob[stop]))


def review(rows):
    if any(v["passage"]["saving"]<=0 and k not in PARTS for k,v in GRID.items() if k in FULL):
        raise ArithmeticError("unresolved")
    report = {k:[rows[k][h] for h in ("fixed","exit","minimum")] for k in PARTS}
    return dict(flags=[],tests=rows["tests"]["tests"],report=report,
                strict=sum(rows[k]["minimum"]<v["fixed"] if k in PARTS
                           else v["passage"]["saving"]>0 for k,v in GRID.items() if k in FULL))


if __name__=="__main__":
    submit("motorfront",PARTS,["meter.py","chain.py","chain-plan.md","motorchain.json",
           "scale.py","scale_study.py","passage.py","motorscale.json","test_scale.py",
           "front.py","test_front.py"],evaluate,review)
