"""Test the homogeneous proof, then change the quality of one interface."""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .meter import LEVELS
from .chain import solve, unequal

PARTS = [str(j)+str(r)+str(k) for j in LEVELS for r in (7,8) for k in (2,3,4,6,8,12)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.actuator.test_chain","foundations.agency.actuator.test_meter")
    j,r,d = int(k[0]),int(k[1]),int(k[2:])
    out = solve(d,j,r,16)
    changed = {}
    if d==2:
        archive = json.loads(Path(__file__).with_name("motorpick.json").read_text())["results"][k[:2]]["rows"]
        if any(out["values"][int(n)]!=F(row["signed"]) for n,row in archive.items()):
            raise ArithmeticError("previous")
        changed = {v:unequal(j,v,r,16) for v in LEVELS if v>j}
    return plain(dict(flags=["order"] if out["violations"] else [],homogeneous=out,changed=changed))


def review(rows):
    points = [(F(z["gap"]),k,t,z["first"]) for k in PARTS for t,z in rows[k]["changed"].items()]
    return plain(dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                 states=sum(rows[k]["homogeneous"]["states"] for k in PARTS),
                 actions=sum(rows[k]["homogeneous"]["actions"] for k in PARTS),
                 unequal=len(points),miss=sum(v[0]>0 for v in points),peak=max(points)))


if __name__=="__main__":
    submit("motorchain",PARTS,["meter.py","chain-plan.md","motorpick.json","chain.py",
           "test_chain.py","test_meter.py"],evaluate,review)
