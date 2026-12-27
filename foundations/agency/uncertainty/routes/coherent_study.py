"""Check a frame-independent reference against a classical record."""
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from . import coherent as q
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-coherent"
FILES = [*(D/x for x in ("__init__.py","coherent-plan.md","coherent-plan-push.json","coherent.py",
                         "test_coherent.py","nmr.json")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
SIZES = (2,3,4,5,7,9,14,28,48,90)
PARTS = ["tests","nmr",*(f"spin-{n}-{j}" for n in range(1,9) for j in range(6)),
         *(f"copy-{d}" for d in SIZES),*(f"cost-{i}" for i in range(1,9))]
AXES = ((1,0,0),(0,1,0),(0,0,1),(2,-3,7),(-1,4,3),(5,5,5))
ANGLES = (0.,np.pi,np.pi/2,1.234,-2.324,.08)


def spin(n,j):
    sector,d = q.best(n)
    family = q.couple(n)
    matrix = np.concatenate([v.reshape(-1,1<<n) for v in family.values()])
    flags = []
    errors = [float(abs(matrix@matrix.T-np.eye(1<<n)).max())]
    if {r:t.shape[1] for r,t in family.items()}!=q.blocks(n):
        flags.append("dimension")
    v = q.highest(n,sector)
    a = v.reshape(-1,1<<n)
    b = family[sector].reshape(-1,1<<n)
    errors.append(float(abs(a.T@a-b.T@b).max()))
    u = q.turn(AXES[j],ANGLES[j])
    U = q.product([u]*n)
    for basis in (family[sector],v):
        p,eb = q.probability(basis,U)
        errors.extend([abs(p-1),abs(eb-1/d)])
    # Keep one chosen physical basis on broken symmetries.
    drift = []
    for eps in (0.01,.1,1.,np.pi):
        single = q.turn((0,0,1),eps)
        bad = q.product([single@u]+[u]*(n-1))
        drift.append(q.probability(family[sector],bad)[0])
    x = np.arange(1<<n)
    if n>=2:
        x = (x&~3)|((x&1)<<1)|((x&2)>>1)
    swapped = q.probability(family[sector],U[x])[0]
    if max(errors)>2e-11:
        flags.append("collective")
    return dict(flags=flags,n=n,d=d,sector=sector,max_error=max(errors),
                drift=drift,permuted=swapped)


def copies(d):
    flags = []
    rows = []
    for v in (0.,.01,.10,.25,.5,.75,.9,.99,1.):
        p,g,b = q.record(d,v)
        exact = (1+(d-1)*v)/d
        expected = (np.sqrt(exact/d)+np.sqrt((d-1)*(1-exact)/d))**2
        if abs(p-exact)>1e-11 or abs(g-expected)>1e-10 or abs(b-g)>2e-7:
            flags.append(v)
        rows.append([v,p,g,b])
    # At identity input the pinching inequality is tight in the equal direction.
    diff = d*np.eye(d)-np.ones((d,d))
    if abs(np.linalg.eigvalsh(diff)[0])>1e-10:
        flags.append("pinching")
    return dict(flags=flags,rows=rows)


def cost(m):
    flags = []
    for b in range(3*m,96):
        adaptive,n = q.drop(m,b)
        single,size = min((q.uniform(m,b,k),k) for k in range(3,b+1))
        if adaptive>single:
            flags.append(b)
        if adaptive<=F(1,100) and q.drop(m,b-1)[0]>F(1,100):
            point = dict(first=b,n=n,survival=str(adaptive),before=str(q.drop(m,b-1)[0]),
                         uniform_at_first=str(single))
        if single<=F(1,100):
            break
    else:
        raise ArithmeticError("Increase budget range")
    # Independent forward propagation of the adaptive policy over all outcomes.
    live = {(m,point["first"]):F(1)}
    miss = F(0)
    while live:
        remaining = {}
        for (k,t),weight in live.items():
            n = q.drop(k,t)[1]
            if not n:
                if k:
                    miss += weight
                continue
            d = q.best(n)[1]
            for state,w in (((k,t-n),weight/d),((k-1,t-n),weight*(d-1)/d)):
                remaining[state] = remaining.get(state,0)+w
        live = remaining
    if miss!=F(point["survival"]):
        flags.append("forward")
    return dict(flags=flags,uniform=b,size=size,**point)


def nmr():
    raw = json.loads((D/"nmr.json").read_text())
    out = {}
    for kind in ("encoded","un"):
        readings = raw[kind]
        for block,obs in readings.items():
            ideal = 1. if kind=="encoded" else (0.5 if len(block)==1 else .25)
            control = readings["0"*len(block)] if kind=="encoded" else ideal
            out[kind+"-"+block] = dict(observed=obs,ideal=ideal,ideal_minus_data=ideal-obs,
                                       reference=control,reference_minus_data=control-obs)
    return dict(data=out,flags=[] if len(out)==11 else ["missing"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_coherent")
    if part=="nmr":
        return nmr()
    key,*args = part.split("-")
    return {"copy":copies,"cost":cost,"spin":spin}[key](*map(int,args))


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    series = [r for r in rows.values() if "max_error" in r]
    if not any(r["drift"][-1]<.99 for r in series) or not any(r["permuted"]<.99 for r in series):
        flags.append("no adverse")
    return dict(flags=flags,tests=rows["tests"]["tests"],sectors=len(series),
                worst=max(r["max_error"] for r in series),
                costs={str(m):rows[f"cost-{m}"] for m in range(1,9)})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
