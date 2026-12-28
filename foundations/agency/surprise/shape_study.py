"""First-return reductions on weighted calls, with ticket-based point checks."""
from fractions import Fraction as F

from . import shapes as s
from .batch import submit,tests

RATES = (0,2,6,10,12,14,15,16)
HEIGHTS = (2,3,5,8)
PARTS = ["points"]+[f"w{i}" for i in range(len(RATES)*len(HEIGHTS))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_shapes")
    if k=="points":
        grid = (F(0),F(4117,4739),F(7,8),F(2069,2359),F(1))
        values = {str(r):[str(v) for v in s.two(r)] for r in grid}
        skip,paid,old = map(F,values["7/8"])
        risk = 1-skip/paid
        return dict(flags=[] if paid>skip>old else ["value"],scores=values,
                    lethal=str(risk),percent=float(risk*100),debit=[str(v) for v in s.two(F(1),2)])
    i,j = divmod(int(k[1:]),len(HEIGHTS))
    return s.challenge(RATES[i],HEIGHTS[j])


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                points=rows["points"],comparisons=sum(len(rows[k]["times"]) for k in PARTS[1:]),
                conditional=[k for k in PARTS[1:] if rows[k]["conditional"]])


if __name__=="__main__":
    submit("shapes",PARTS,["compression-plan.md","shapes.py","test_shapes.py","demand.py",
           "../lifetime/cell.py","../lifetime/mark.py","../lifetime/forward.py"],evaluate,review)
