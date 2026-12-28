"""Damage, reversible receipt, immediate overwrite and extra ideal storage."""
from fractions import Fraction as F
import json
from pathlib import Path

from . import loan
from .batch import plain, submit, tests
from ..continuity.inherit import compare

SITES = sorted({F(i,32) for i in range(33)} | {F(num,den) for num,den in
               ((64,6783),(905,7497),(832,1785),(953,1785),(6592,7497),(6719,6783))})
PARTS = [f"z{i}" for i in range(len(SITES))]
RATES = (F(0),F(1,1024),F(1,128),F(1,32),F(1,8),F(1,4),F(3,8),F(1,2))


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_loan","foundations.agency.continuity.test_inherit",
                     "foundations.agency.continuity.test_order")
    z = SITES[int(k[1:])]
    old = compare(z)
    flags = list(old["flags"])
    if (32*z).denominator==1:
        path = Path(__file__).parent.parent/"continuity"/"inherit.json"
        if plain(old)!=json.loads(path.read_text())["results"][f"i{int(32*z)}"]:
            flags.append("archive")
    baseline = loan.optimize(z,kind="reserve")
    swap = loan.optimize(z,kind="overwrite")
    if baseline["score"]!=old["scores"][2] or swap["score"]!=baseline["score"]:
        flags.append("overwrite")
    points = []
    for p in RATES:
        best = loan.optimize(z,p)
        if best["score"]<baseline["score"] or best["score"]>old["scores"][-1]:
            flags.append(["range",str(p)])
        if points and points[-1]["score"]<best["score"]:
            flags.append(["damage",str(p)])
        points.append(best)
    if points[-1]["score"]!=baseline["score"]:
        flags.append("fair flip")
    possible = F(119,121)*abs(1-2*z)>=F(47,63)
    if possible!=(points[0]["score"]==old["scores"][-1]):
        flags.append("after capacity")
    return plain(dict(flags=flags,z=z,reserved=baseline,overwritten=swap,ideal=old["scores"][-1],
                      rates=RATES,policies=points))


def review(rows):
    for k in PARTS:
        if rows[k]["z"]=="0":
            samples = [[p,r["score"],r["export"],r["code"]] for p,r in
                       zip(rows[k]["rates"],rows[k]["policies"])]
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                sites=len(PARTS),rates=plain(RATES),matched=samples,
                gains=[sum(F(rows[k]["policies"][j]["score"])>F(rows[k]["reserved"]["score"])
                           for k in PARTS) for j in range(len(RATES))])


if __name__=="__main__":
    submit("loan",PARTS,["test_loan.py","../continuity/inherit.json","../continuity/test_inherit.py",
           "../continuity/test_order.py","../continuity/order.py"],evaluate,review)
