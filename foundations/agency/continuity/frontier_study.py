"""Verify every support price in the grid against the complete program cloud."""
from fractions import Fraction as F

from . import frontier as f
from .batch import plain, submit, tests

BELIEFS = sorted({F(j,32) for j in range(16,33)} | {F(11,14),F(55,56),f.BASE})
PARTS = ["risk"]+[f"p{i}" for i in range(len(BELIEFS))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_frontier")
    a,b = [f.reversal(m) if k=="risk" else f.audit(m,BELIEFS[int(k[1:])]) for m in (5,6)]
    if a!=b:
        a["flags"].append("maintenance")
    return plain(a)


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                risk=rows["risk"],base=rows["p"+str(BELIEFS.index(f.BASE))],
                prices={rows[k]["belief"]:rows[k]["price"] for k in PARTS if "price" in rows[k]})


if __name__=="__main__":
    submit("frontier",PARTS,["replacement-plan.md","frontier.py","test_frontier.py",
           "../lifetime/cell.py","../lifetime/mark.py","../lifetime/forward.py"],evaluate,review)
