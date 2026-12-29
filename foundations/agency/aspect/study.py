"""A change in explanatory assumptions can be invisible at every ordinary port."""
from fractions import Fraction as F

from ..continuity.batch import submit, plain, tests
from .model import ROUTES, audit

PARTS = [str(x)+str(y) for x in range(5) for y in range(5)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.aspect.test_aspect")
    p,share = F(int(k[0]),8),F(int(k[1]),4)
    results = {name:audit(p,share,name) for name in ROUTES}
    flags = []
    for name,row in results.items():
        target = 4*share*p*(1-p)*abs(1-2*p) if name in ("loop","silent") else 0
        if row["score"]!=target:
            flags.append(name)
        if name!="filtered" and row["tap"]!=1-2*share*p*(1-p):
            flags.append("tap")
    return plain(dict(flags=flags,p=p,share=share,routes=results))


def review(rows):
    runs = [r for k in PARTS for r in rows[k]["routes"].values()]
    series = [rows["2"+str(i)]["routes"]["loop"] for i in range(5)]
    return dict(flags=[],tests=rows["tests"]["tests"],settings=len(runs),
                trees=sum(r["policies"] for r in runs),records=sum(r["records"] for r in runs),
                quarter=[(r["score"],r["tap"]) for r in series])


if __name__=="__main__":
    submit("aspect",PARTS,["../aspect/"+name for name in
           ("__init__.py","protocol.md","model.py","test_aspect.py")],evaluate,review)
