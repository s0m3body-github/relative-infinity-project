"""Check both witnesses across all tested orders and the 15-vote physical words."""
from fractions import Fraction
from math import comb, log2
from .batch import submit, tests
from .filters import mass, masks_check, check

PARTS = [str(n) for n in range(1,33)]


def bits(p):
    return sum(-float(q)*log2(q) for q in (p,1-p) if q)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.test_filter")
    n = int(k)
    total = 0
    for m in range(1,n+1):
        for d in range(1,m+1):
            for b in (n,2*n):
                check(n,m,d,b)
                total += 1
    example = {}
    if n<=8:
        d = n
        lo,hi = check(15,8,d,16)
        p = Fraction(sum(comb(15,i)*15**(15-i) for i in range(8,16)),16**15)
        if not lo<=p<=hi:
            raise ArithmeticError("independent limit")
        example = dict(tail=list(map(str,(lo,p,hi))), bits=list(map(bits,(lo,p,hi))),
                       histograms=[mass(15,8,d,16,u) for u in (False,True)],
                       inspected=[masks_check(15,8,d,16,u) for u in (False,True)])
    return dict(flags=[], comparisons=total, example=example)


def review(rows):
    total = sum(rows[p]["comparisons"] for p in PARTS)
    flags = []
    if total!=2*comb(34,3):
        flags.append("missing comparisons")
    for d in range(1,9):
        ex = rows[str(d)]["example"]
        if ex["inspected"] != [sum(comb(15,k) for k in range(d+1))]*2:
            flags.append("word coverage")
    return dict(flags=flags, tests=rows["tests"]["tests"], comparisons=total,
                inspected_orders=[rows[str(d)]["example"]["tail"] for d in range(1,9)],
                outside=mass(4,2,1,2,False))


if __name__=="__main__":
    submit("throughfilter",PARTS,["filter-plan.md","filters.py","test_filter.py"],evaluate,review)
