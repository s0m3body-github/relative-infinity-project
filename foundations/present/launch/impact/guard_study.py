"""Known fixtures challenge the observer's consistency check with no preparation labels."""
from itertools import product
from math import pi, sqrt
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .refine import LEVELS, signed_fit, verdict
from .assess import HERE as D
from ..shape import witnessed
from ..radar import fit

FILES=[*(D/f for f in ("__init__.py","protocol.md","push.json","receiver-plan.md","receiver-push.json",
                       "assess.py","refine.py","test_guard.py")),D.parent/"radar.py",D.parent/"shape.py",
         f"rip_queue/studies/present-guard.json", f"rip_queue/recipes/present-guard-run.json",
         f"rip_queue/recipes/present-guard-score.json"]
PARTS=["tests", *(f"{n}_{s}_{q}" for n,s,q in product((32,64),(-1,0,1),range(4)))]
CASES=("rigid","rotation","bias","turn","breathing","oscillation")


def require_straight(label,error):
    return label if error<=.002 else "abstain"


def fixture(n,v,offset,kind):
    x=np.arange(-9*n,9*n+1)/n
    t=np.arange(-1,32*n+1)[:,None]/n
    scale=sqrt(1-v*v)
    z=x-offset/n
    wave=.01*np.cos(pi*t/8)
    width=1+wave if kind=="breathing" else 1.
    shift=wave if kind=="oscillation" else 0.
    density=.32/(1+.6*np.cosh(.8*(z-v*t-shift)/(scale*width)))
    phase=sqrt(.84)*(t-v*z)/scale+(2.9 if kind=="rotation" else 0.)
    field=np.sqrt(density)*np.exp(1j*phase)
    fits,excursion=[],0.
    for level in LEVELS:
        packet=[]
        for j in range(1,len(t)):
            for r in witnessed(field[j-1],field[j],level,j-1,n):
                if (r.station if r.enters else -r.station)>0 and kind in ("bias","turn"):
                    a=r.phase+(.0005 if kind=="bias" else 2*pi)
                    r=r._replace(phase=float(np.angle(np.exp(1j*a))))
                packet.append(r)
        fits.append(signed_fit(packet,0,32))
        report=fit(packet,0,32)
        if not report:
            raise ValueError("lost fixture")
        excursion=max(excursion,max(z["excursion"] for z in report["sides"]))
    answer=verdict(fits)
    return dict(decision=answer,guarded=require_straight(answer,excursion),excursion=excursion,
                velocity=[z["v"] for z in fits],residual=[z["residual"] for z in fits])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_guard")
    n,s,q=map(int,part.split("_"))
    rows={k:fixture(n,s*.0002,q/4,k) for k in CASES}
    flags=[]
    correct=("left","abstain","right")[s+1]
    for k in CASES:
        expected=correct if k in ("rigid","rotation","turn") else "abstain"
        if rows[k]["guarded"]!=expected:
            flags.append(k)
    return dict(rows=rows,flags=flags)


def review(rows):
    results={}
    for k in CASES:
        readings=[q["rows"][k] for part,q in rows.items() if part!="tests" and "_0_" not in part]
        results[k]={field:sum(r[field]!="abstain" for r in readings) for field in ("decision","guarded")}
        results[k]["range"]=[f(r["excursion"] for r in readings) for f in (min,max)]
    ok=any(results[k]["decision"] for k in ("breathing","oscillation"))
    return dict(tests=rows["tests"]["tests"],moving=results,flags=[] if ok else ["no wrong acceptance"])


if __name__=="__main__":
    run("present-guard",PARTS,FILES,evaluate,review)
