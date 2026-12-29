"""Every pair of output laws at distinct delays, plus real frame corruptions."""
from fractions import Fraction as F
from itertools import combinations,product
from ..batch import submit,tests
from .ports import aligned
from .faults import replay
from .overlap import FRAME,histograms,disconnected

LAGS = [str(d)+str(e)+str(j) for d,e in combinations(range(1,6),2) for j in (0,1)]
FRAMES = ["f"+str(i) for i in range(16)]
PARTS = LAGS+FRAMES


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.lag.test_overlap")
    if k[0]=="f":
        i = int(k[1:])
        disconnected(aligned()[i])
        return dict(flags=[],paths=replay(FRAME,i,True))
    d,e,j = map(int,k)
    inputs = [(0,)*8,(0,1,2,3,1,1,0,2)][j]
    left,right = histograms(inputs,d),histograms(inputs,e)
    spans = set()
    for a,b in product(left,right):
        overlap = len(a.keys() & b.keys())
        # All positive counts have been checked to be one.
        tv = 1-F(overlap,max(len(a),len(b)))
        spans.add((overlap,tv))
    if spans!={(1<<(d+e),1-F(1,1<<(len(inputs)-d)))}:
        raise ArithmeticError(("wrong overlap",d,e,spans))
    cells,tv = spans.pop()
    return dict(flags=[],common=cells,variation=str(tv),
                rejected_forecast=str(1-F(1,1<<(len(inputs)-e))),pairs=len(left)*len(right))


def review(rows):
    paths = sum(rows[k]["paths"] for k in FRAMES)
    pairs = sum(rows[k]["pairs"] for k in LAGS)
    return dict(flags=[] if paths==16*2048*31 and pairs==5120 else ["coverage"],
                tests=rows["tests"]["tests"],frame_paths=paths,pairs=pairs,
                example=rows["150"])


if __name__=="__main__":
    submit("lagoverlap",PARTS,["lag/"+s for s in ("__init__.py","protocol.md",
           "reversal-plan.md","ports.py","delay.py","faults.py","overlap.py",
           "test_overlap.py")],evaluate,review)
