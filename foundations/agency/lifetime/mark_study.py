"""Certify pooled decision records at a silent refill and a switch change."""
from fractions import Fraction as F

from . import mark
from .batch import submit, tests

GRID = sorted({F(i,72) for i in range(73)} | {F(i,7200) for i in (699,701)})
DRIFTS = [F(0),F(1,196),F(1,100),F(1,98),F(1,90),F(1,2),F(99,100),F(1)]
POINTS = [(x,s) for s in DRIFTS for x in (GRID if not s else
          sorted({F(0),F(1,200),F(7,144),F(7,72),F(1,2),F(1)}))]
PARTS = [f"m{i}" for i in range(len(POINTS))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_mark")
    rho,s = POINTS[int(k[1:])]
    actual = mark.frozen(rho,s)
    best = mark.optimize(rho,s)
    flags = []
    pilot = F(23,32)+F(21,8192)*(1-98*s)
    optimum = F(23,32)+F(21,8192)*max(0,1-98*min(s,1-s))
    if actual["protected"] != pilot or actual["bit"] != pilot:
        flags.append("hit memory")
    if actual["charged"] != F(27,128) or actual["marked"] != pilot-F(216,8192)*rho:
        flags.append("refill")
    if best["full"]!=optimum or best["bit"]!=optimum or best["reserves"]!=F(23,32):
        flags.append("access")
    benchmark = max(F(23,32),optimum-F(216,8192)*rho)
    if not benchmark <= best["debit"] <= optimum:
        flags.append("range")
    return dict(flags=flags, better=best["debit"]>benchmark, rho=str(rho), drift=str(s),
                **{k:str(v) for k,v in (actual | best).items()},
                frozen_bit=str(actual["bit"]))


def review(rows):
    selected = [rows[k] for k in PARTS if rows[k]["drift"]=="0"]
    return dict(tests=rows["tests"]["tests"],cases=len(PARTS),grid=len(selected),
                flags=[k for k in PARTS if rows[k]["flags"]],
                better=[k for k in PARTS if rows[k]["better"]],
                examples=[r for r in selected if r["rho"] in ("0","7/72","1","1/2")])


if __name__=="__main__":
    submit("refill",PARTS,["cell.py","mark.py","test_mark.py"],evaluate,review)
