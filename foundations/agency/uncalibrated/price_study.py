"""Test a one-payment upper bound at every initial state, including empty support."""
from fractions import Fraction as F
from .batch import plain,submit,tests
from .body import STARTS
from .price import certificate,ratio

PARTS = [str(x) for x in range(1,9)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_price","foundations.agency.uncalibrated.test_body")
    states = {str(x)+str(y):certificate((x,y)) for x,y in STARTS if x==int(k)}
    return plain(dict(flags=[],states=states,bounds=[ratio(1),ratio(2)]))


def review(rows):
    states = {key:value for k in PARTS for key,value in rows[k]["states"].items()}
    result = {}
    for i,name in enumerate(("law","polarity")):
        w = {k:v[i] for k,v in states.items()}
        result[name] = dict(unproved=[k for k,r in w.items() if not r["proved"]],
                            maxDepth=max(r["finite"] for r in w.values()),
                            exceptions={k:r["exceptions"] for k,r in w.items() if r["exceptions"]},
                            ties=sum(len(r["ties"]) for r in w.values()),
                            minRatio=min(F(r["tail"]) for r in w.values() if r["tail"] is not None))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],bounds=rows["8"]["bounds"],**result))


if __name__=="__main__":
    submit("lawprice",PARTS,["body.py","price.py","test_body.py","test_price.py","price-plan.md",
                            "lawbody.json"],evaluate,review)
