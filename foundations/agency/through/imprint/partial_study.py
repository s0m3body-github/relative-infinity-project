"""Cover small integers, large thresholds and translation-breaking apparatuses."""
from math import isqrt
from .batch import submit,tests
from .partial import access,adversary

SIZES = (8,16,24,32,48,64,96,128,192,256,384,512,768,1024,1536,2048,3072,4096)
TINY = [(n,b) for n in range(2,11) for b in range((n-1)//2+1)]
PARTS = list(map(str,range(len(SIZES)+len(TINY))))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.imprint.test_partial")
    i = int(k)
    if i<len(SIZES):
        n = SIZES[i]
        b = n//8
        cut = 3*n//4
        rs = sorted({0,n//2,n,cut-1,cut,cut+1,7*n//8,
                     *(min(n,cut+j*isqrt(n)) for j in (1,2,4,8)),
                     min(n,cut+isqrt(n*isqrt(n)))})
    else:
        n,b = TINY[i-len(SIZES)]
        rs = range(n+1)
    rows = [access(n,r,b) for r in rs]
    cases = [adversary(n,r,b) for r in rs if i>=len(SIZES) and 2<=r<n and n-r<=5]
    worst = max(x["error"] for x in rows+cases)
    return dict(flags=[] if worst<1e-10 else ["threshold"],rows=rows,checks=cases,error=worst)


def review(rows):
    a = [rows[k] for k in PARTS]
    checks = [x for t in a for x in t["checks"]]
    return dict(flags=[] if any(x["cross"]>.01 for x in checks) else ["adverse"],
                tests=rows["tests"]["tests"],cases=sum(len(x["rows"]) for x in a),
                adverse=len(checks),fail_extension=sum(x["cross"]>1e-8 for x in checks),
                error=max(x["error"] for x in a),primary=[
                    [x["r"],x["width"],x["sine"],x["upper"],x["relaxed"]]
                    for x in a[SIZES.index(1024)]["rows"]])


if __name__=="__main__":
    submit("partial",PARTS,["partial.py","test_partial.py","partial.md","meter.py","hidden.py"],
           evaluate,review)
