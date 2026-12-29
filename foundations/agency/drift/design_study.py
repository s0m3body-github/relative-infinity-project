"""Compare sensing before and after the purpose of the assay is announced."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

from .batch import plain, submit, tests
from .design import compare
from .tree import audit

PARTS = ["".join(map(str,row)) for row in product((7,8),(0,4,6,7,8),(6,8),(7,8),(0,1))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_design","foundations.agency.drift.test_channel")
    a,g,c,r,h = map(int,k)
    z = compare((a,g,c,r),h,6)
    certificate,details = audit(a,g,c,r,h)
    issued = Path(__file__).with_name("issued")/"design-gap.json"
    if z!=certificate or plain(z)!=json.loads(issued.read_text())["results"][k]["rows"]:
        raise ArithmeticError(("records",k))
    if a==g==8 and h:
        old = Path(__file__).parent.parent/"actuator"/"motorpick.json"
        original = json.loads(old.read_text())["results"][k[2:4]]["rows"]
        for n,v in z.items():
            ref = original[str(n)]
            if (v["signed"],v["live"],v["fixed"])!=tuple(F(ref[s]) for s in ("signed","available","fixed")):
                raise ArithmeticError("stationary limit")
    if not h and z[2]["signed"]!=F(1,2):
        raise ArithmeticError("alias")
    return plain(dict(flags=[],rows=z,details=details))


def review(rows):
    report = {}
    for h in "01":
        for key in ("late","topic","fixed","live"):
            values = [(F(z[key]) if key in ("late","topic") else F(z["signed"])-F(z[key]),n,k)
                      for k in PARTS if k[-1]==h for n,z in rows[k]["rows"].items()]
            report[h+key] = dict(strict=sum(x>0 for x,n,k in values),peak=max(values),
                first=min(((n,k,x) for x,n,k in values if x>0),default=None))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report,
                 records=sum(d["records"] for k in PARTS for d in rows[k]["details"].values())))


if __name__=="__main__":
    submit("driftfree",PARTS,["pairs.py","test_channel.py","design.py","test_design.py","tree.py",
           "issued/test_design.py.txt","issued/design_study.py.txt","issued/design-gap.json"],
           evaluate,review)
