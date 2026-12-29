"""All integer two-bit distributions of mass 64 and the analytic extremum."""
from fractions import Fraction as F
from .batch import submit,tests
from .budget import examine,peak_interval

PARTS = [str(i) for i in range(32)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.shared.test_budget","foundations.agency.aspect.test_aspect")
    maximum = F(-1)
    count = different = 0
    witnesses = []
    for a in range(int(k),65,32):
        for b in range(65-a):
            for c in range(65-a-b):
                row = [a,b,c,64-a-b-c]
                x,y,_ = examine(row)
                diff = abs(x-y)
                count += 1
                different += int(bool(diff))
                if diff>maximum:
                    maximum,witnesses = diff,[]
                if diff==maximum:
                    witnesses.append(row)
    return dict(flags=[],count=count,different=different,maximum=str(maximum),
                examples=witnesses[:4],attained=len(witnesses))


def review(rows):
    n = sum(rows[k]["count"] for k in PARTS)
    top = max(PARTS,key=lambda k:F(rows[k]["maximum"]))
    best = F(rows[top]["maximum"])
    lo,hi = peak_interval()
    return dict(flags=[] if best<lo and n==47905 else ["count or bound"],
                tests=rows["tests"]["tests"],cases=n,unequal=sum(rows[k]["different"] for k in PARTS),
                peak=str(best),grid=format(float(best),".13g"),example=rows[top]["examples"][0],
                continuum=format(float(lo),".13g"),bracket=[str(lo),str(hi)])


if __name__=="__main__":
    submit("jointscale",PARTS,["budget.py","test_budget.py","../aspect/model.py",
                              "../aspect/test_aspect.py","../aspect/__init__.py","../aspect/aspect.json"],
           evaluate,review)
