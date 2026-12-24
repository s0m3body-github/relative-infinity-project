"""Compare the earlier MMT calibration with the spectroscopic eclipse exception."""
from fractions import Fraction as F
import json
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import conditions as d
from .conditions import h,U,I

SOURCE=dict(previous=d.SOURCE,files={k:sha(h.HERE/k) for k in
            ("velocity.py","hermes-conditions.json")})
SPEEDS={"old-centre":"616.9","new-centre":"617.9","old-formal-1":"620.4",
        "old-adopted-1":"621.9","new-1":"623.7","old-formal-2":"623.9",
        "old-adopted-2":"626.9","new-2":"629.5"}


def trial(setting):
    # Stay just below each target. All optical inputs apart from projected speed
    # keep the two-error spectroscopic calibration.
    target=F(SPEEDS[setting])
    limit=float(target)-0.00001
    box=h.box("spectra",2)
    box[-1]=I(target-F("0.00002"),target)
    best={}
    goal=float(h.CLOCKS["eclipses"][0])
    count=0
    for i in range(129):
        x=.2410001+(.2809999-.2410001)*i/128
        for inc in (84.30001,85.3,86.3,87.3,88.29999):
            y=h.clipped(x,inc,.4510001,.5669999,limit)
            if y is None or abs(h.velocity(x,y,inc)-limit)>1.e-7:
                continue
            for a,b in ((.03596,.01319),(.03414001,.01384999)):
                state=[x,y,a,b,inc]
                q=h.a.quantities(state)
                count+=1
                for name,p,allow in (("spin",1,1),("zero",1,0),("delayed",q["power"],1)):
                    mag=q["G"]*p
                    spin=max(0.,min(float(allow),(1-mag/goal)/q["feedback"]))
                    loss=abs(goal-mag/(1-spin*q["feedback"]))
                    prior=((x-.261)/.010)**2+((y-.509)/.029)**2+(inc-86.3)**2
                    score=(round(loss,10),int(a!=.03596),prior)
                    if name not in best or score<best[name][0]:
                        best[name]=(score,state,spin)
    out={}
    for name,(_,state,spin) in best.items():
        val=h.a.exact(state)
        out[name]={law:h.audit(state,val,box,law,spin) for law in ("prompt","profile","legacy")}
    if len(out)!=3:
        raise ArithmeticError("missing velocity trial")
    return dict(target=str(target),tried=count,examples=out)


def score():
    data,ids=collect("j0651-hermes-velocity",dict(setting=list(SPEEDS)),
                     lambda v:v["sources"]==SOURCE)
    bounds=json.loads((h.HERE/"hermes-conditions.json").read_bytes())
    thresholds={key:z[d.KEYS.index("K1")][0] for key,z in bounds["ranges96"].items()
                if key.startswith("128/")}
    if set(thresholds)!={"128/"+law+"/"+name for law in d.TARGET for name in d.LOW}:
        raise ArithmeticError("missing necessary condition")
    comparison={}
    for key,v in SPEEDS.items():
        row=data[key,]["row"]
        if F(row["target"])!=F(v) or any(t["eleven"]<=h.r.EC.THRESHOLD[11]
                for pair in row["examples"].values() for t in pair.values()):
            raise ArithmeticError("velocity or adverse control")
        excluded={k:F(z,U)>F(v) for k,z in thresholds.items()}
        for pair in row["examples"].values():
            if pair["profile"]["passes"]["eclipses"][1] and any(excluded.values()):
                raise ArithmeticError("inconsistent speed exclusion")
        comparison[key]=dict(**row,excludes_delayed_below_cap=excluded)
    return dict(inputs=ids,sources=SOURCE,thresholds96=thresholds,unit=U,results=comparison)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="trial":
        par=dict(setting=args[0])
        evidence("reading",dict(parameters=par,sources=SOURCE,row=trial(**par)))
    else:
        raise ValueError(action)
    verdict("diagnostic")
