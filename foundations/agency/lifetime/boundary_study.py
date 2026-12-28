"""Bound the full rate square from a diagonal and separate affine interpolation."""
from fractions import Fraction as F
from itertools import product

from .batch import submit,tests
from .boundary import MIX,enumerate_codes,cheaper

POINTS = [((s,r),) for s,r in product((F(0),F(1,196),F(1,98),F(1,2)),
          (F(0),F(1,144),F(7,144),F(1,13),F(7,72),F(1)))] + [MIX]
PARTS = [f"c{i}" for i in range(len(POINTS))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_boundary")
    scenarios = POINTS[int(k[1:])]
    s,r = scenarios[0]
    value,charge = enumerate_codes(scenarios)
    score,cost = cheaper(r)
    target = F(23,32) if scenarios==MIX else (5888+max(0,21-2058*s-216*r))/8192
    flags = []
    if value != target:
        flags.append("square")
    if cost != F(21,128) or score!=(5909-273*r)/8192:
        flags.append("alternative")
    return dict(flags=flags,scenarios=[[str(x),str(y)] for x,y in scenarios],
                best=str(value),expense=str(charge),cheap=str(score),cost=str(cost))


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                endpoint=rows["c0"],interior=rows["c1"],coefficient=rows[PARTS[-1]])


if __name__=="__main__":
    submit("debit",PARTS,["boundary-plan.md","cell.py","mark.py","boundary.py","test_boundary.py"],evaluate,review)
