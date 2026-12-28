"""Exhaust exact policy frontiers at fixed fuel, comparing every horizon from birth."""
from fractions import Fraction as F
from itertools import product

from .batch import plain, submit, tests
from .audit import tree
from .channel import UNIT, EVENT, CORRECT
from .plans import Planner, informed

DRIFT = (0,F(1,8192),F(1,2048),F(1,512),F(1,256),F(1,128),F(1,98),
         F(1,64),F(1,32),F(1,16),F(1,14),F(1,2))
STOCK = (6,18,30,33,35,36,39,48,72)
GRID = list(product(DRIFT,STOCK))
PARTS = [f"f{i}" for i in range(len(GRID))]


def fixed(h,b,w):
    # Same sign every time. Try k consecutive flags, then coast.
    l = r = F(1,2)
    best = F(7,8)**h
    for i in range(min(h,b//3)):
        u,v = l*238/UNIT,r*42/UNIT
        l,r = (1-w)*u+w*v,w*u+(1-w)*v
        best = max(best,(l+r)*F(7,8)**(h-i-1))
    return best


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.reliance.test_plans")
    w,b = GRID[int(k[1:])]
    full,erased = Planner(w,True),Planner(w,False)
    limit = 24 if not w else 16
    flags = []
    first = {}
    width = 0
    history = []
    for h in range(1,limit+1):
        a,e = full.value(h,b),erased.value(h,b)
        wait,blind,oracle = F(7,8)**h,fixed(h,b,w),informed(h,b)
        if not wait<=blind<=e<=a<=oracle:
            flags.append(["order",h])
        if (h<=2 or w>=F(1,14)) and a!=wait:
            flags.append(["skip",h])
        for plan in (full,erased):
            points = plan.path(h,b)
            width = max(width,len(points))
            if points!=tuple((y,x) for x,y in reversed(points)):
                flags.append(["symmetry",h])
            if h<=3:
                p = F(13,14)
                if tree(h,b,p,w,plan.keep)!=plan.value(h,b,p):
                    flags.append(["direct",h])
        for name,cond in (("fixed",blind>wait),("erased",e>wait),("full",a>wait),
                          ("memory",a>e),("selection",e>blind)):
            if cond:
                first.setdefault(name,h)
        history.append([a,e,blind,wait,oracle])
    return plain(dict(flags=flags,w=w,b=b,first=first,limit=limit,width=width,
                      scores=history,birth=EVENT*CORRECT*a,
                      full_cut=full.cut(limit,b),erased_cut=erased.cut(limit,b)))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    for i in range(len(DRIFT)):
        band = [rows[f"f{i*len(STOCK)+j}"] for j in range(len(STOCK))]
        for left,right in zip(band,band[1:]):
            if any(F(x)>F(y) for u,v in zip(left["scores"],right["scores"]) for x,y in zip(u,v)):
                flags.append(["fuel",i])
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),
                horizon_cases=sum(rows[k]["limit"] for k in PARTS),
                scores=["full","erased","fixed","wait","informed"],
                width=max(rows[k]["width"] for k in PARTS),
                memory=[k for k in PARTS if "memory" in rows[k]["first"]],
                winners={k:rows[k]["first"] for k in PARTS if rows[k]["first"]})


if __name__=="__main__":
    submit("portfuel",PARTS,["test_plans.py","plans.py","audit.py"],evaluate,review)
