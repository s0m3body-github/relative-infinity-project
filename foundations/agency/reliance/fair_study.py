"""Compare static controller and optimal plans, then bracket fair drift crossovers."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .channel import CORRECT, EVENT
from .fair import boundary, interior, simple, static

HORIZONS = range(12,21)
PARTS = [f"s{i}" for i in range(16)]+[f"{a}{h}" for h in HORIZONS for a in "je"]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.reliance.test_fair")
    i = int(k[1:])
    flags = []
    if k[0]=="s":
        checks = []
        for h in range(4*i+1,4*i+5):
            best = interior(h,0)
            a,e = (static(h,keep) for keep in (True,False))
            gap = F(245*max(0,h-11),32768)*F(7,64)**(h-2)
            if (a,e)!=best or a-e!=gap or (e>F(7,8)**h)!=(h>=12):
                flags.append(h)
            checks.append(dict(h=h,full=a,erased=e,gap=a-e,gain=float(a-e),
                               passive=float(F(7,8)**h),best=float(a),birth=float(EVENT*CORRECT*a)))
        return plain(dict(flags=flags,static=checks))
    keep = k[0]=="j"
    lo,hi = boundary(i,keep)
    left,right = [interior(i,w)[int(not keep)] for w in (lo,hi)]
    if not left>right==F(7,8)**i or hi-lo!=F(1,1<<56):
        flags.append("boundary")
    return plain(dict(flags=flags,h=i,keep=keep,lo=lo,hi=hi,low=float(lo),high=float(hi),
                      left=left,right=right))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    result = []
    for h in HORIZONS:
        j,e = (rows[f"{a}{h}"] for a in "je")
        a,b = F(e["hi"]),F(j["lo"])
        if b<a-F(1,1<<55):
            flags.append(["order",h])
        result.append(dict(h=h,erased=float(a),with_mark=float(b),width=float(b-a),
                           point=str(simple(a,b)) if b>a else None))
    return dict(flags=flags,tests=rows["tests"]["tests"],static=64,brackets=result)


if __name__=="__main__":
    submit("portlife",PARTS,["fair-plan.md","plans.py","test_fair.py","fair.py"],evaluate,review)
