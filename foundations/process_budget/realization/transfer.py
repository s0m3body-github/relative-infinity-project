"""Frozen measurements vs new targets. Optimization is never the acceptance test."""
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from flint import arb
from synthesis.consolidation.returns.pattern.compact.balls import wave
from . import certificate as c, counting as count

PRIOR = Path(wave.__file__).with_name("field.json")
UNIT = 10**10


@lru_cache(None)
def archive(name):
    return json.loads((c.HERE/name).read_text())


def target(m,phase,method="fourth",key="right"):
    row = archive("propagation.json")["trials"][f"{method}-{m}-{phase}"]["snapshots"][-1]
    if row["time"] != 600:
        raise ValueError("Wrong time")
    return list(map(str,row[key]))


def tables(which):
    fine = {str(m):[target(m,i) for i in (26,28,30)] for m in (60,90)}
    if which=="fine":
        return fine
    if which!="band":
        raise ValueError(which)
    old = json.loads(PRIOR.read_text())["results"]
    return {"40":c.load("40"),"40b":c.load("40b"),
            "80":[target(80,i,"second","trap") for i in (26,28,30)],
            "80b":[list(map(str,old[f"{i}-80"]["sites"])) for i in c.P],**fine}


def challenge(pairs):
    out = {}
    for i,sites in zip((27,29),pairs,strict=True):
        signed = [a-float(b) for a,b in zip(sites,target(90,i),strict=True)]
        out[str(i/2)] = dict(signed=signed,worst=max(map(abs,signed)))
    return out


def fixed(sides):
    n = 16 if sides==1 else 33
    tests = {name:c.assess(y,sides,n) for name,y in tables("band").items()}
    extra = [c.off_grid(n,sides,c.witness(n),10**6,p)["sites"] for p in (13.5,14.5)]
    return dict(calibration=tests,intermediate=challenge(extra),
                flags=[k for k,v in tests.items() if not v["accepted"]])


def validate(which,sides,raw):
    n = 16 if sides==1 else 33
    records = {name:c.assess(y,sides,n,raw,UNIT) for name,y in tables(which).items()}
    return dict(records=records,flags=[k for k,v in records.items()
                if not (v["accepted"] and v["lower"]==n and v["labels"]==3)])


def propose(which,sides):
    n = 16 if sides==1 else 33
    gram = np.array([[complex(v) for v in row] for row in c.gram(n)])
    # Linear map from the nine real coordinates to each Hermitian matrix.
    basis = np.array([[[complex(v) for v in row] for row in c.block(r,1)]
                      for r in np.eye(9,dtype=int).tolist()])
    def expectations(x):
        a,b = x[:3], x[9:12]
        return np.stack((.01*(1-a-b),a/sides,(a+.96*b)/sides,b/sides),axis=1).ravel()
    ys = np.array(list(tables(which).values()),float).reshape(-1,12)
    high,low = ys.max(axis=0), ys.min(axis=0)
    def linear(x):
        u = expectations(x)
        return np.r_[u-high+x[-1], low-u+x[-1]]
    offset = linear(np.zeros(19))
    jac = np.stack([linear(row)-offset for row in np.eye(19)],axis=1)
    def eig(x):
        a = np.einsum("i,ijk->jk",x[:9],basis)
        b = np.einsum("i,ijk->jk",x[9:18],basis)
        return np.linalg.eigh(np.array([a,b,gram-a-b]))
    def curve(x):
        return eig(x)[0].ravel()-1e-7
    def gradient(x):
        _,vec = eig(x)
        grad = np.einsum("mik,nij,mjk->mkn",vec.conj(),basis,vec).real
        out = np.zeros((9,19))
        out[:3,:9],out[3:6,9:18] = grad[:2]
        out[6:,:9] = out[6:,9:18] = -grad[2]
        return out
    init = np.r_[np.array(c.witness(n))/1e6,.02]
    ans = minimize(lambda x:x[-1],init,jac=lambda x:np.eye(19)[-1],
                   method="SLSQP",options={"maxiter":1200,"ftol":1e-12},
                   constraints=[dict(type="ineq",fun=linear,jac=lambda x:jac),
                                dict(type="ineq",fun=curve,jac=gradient)])
    raw = [round(float(z)*UNIT) for z in ans.x[:18]]
    try:
        proof = validate(which,sides,raw)
    except ArithmeticError as e:
        proof = dict(flags=[str(e)])
    return dict(which=which,sides=sides,raw=raw,unit=UNIT,success=bool(ans.success),
                status=str(ans.message),iterations=int(ans.nit),cost=float(ans.fun),**proof)


def recalibrate(sides,angle):
    y = tables("fine")["90"]
    # Reuse the integer certifier with the new decimal target.
    lo,hi = 0,256
    while lo+1<hi:
        mid = (lo+hi)//2
        if count.feasible(y,sides,angle,mid):
            hi = mid
        else:
            lo = mid
    _,kernel,_ = count.propose(y,sides,angle,hi)
    _,_,dual = count.propose(y,sides,angle,lo)
    return dict(n=hi,sides=sides,angle=angle,kernel=kernel,dual=dual,
                upper_error=count.primal(y,sides,angle,hi,kernel),
                excluded_error=count.separate(y,sides,angle,lo,dual),flags=[])


def old_count(tag,sides,angle):
    record = archive("measurements.json")["results"][f"count-{tag}-{sides}-{-angle}"]
    n, kernel = record["n"],record["kernel"]
    count.primal(c.load(tag),sides,angle,n,kernel)
    count.separate(c.load(tag),sides,angle,n-1,record["dual"])
    # These transfer differences are numerical diagnostics, not optimization certificates.
    settings = np.arange(26,31)
    p = (1+2*np.sqrt(2)/3*np.sin((settings/2-angle)*np.pi/16))/2
    from scipy.stats import binom
    weights = binom.pmf(np.arange(n+1)[None,:],n,p[:,None])
    tests = weights @ (np.array(kernel)/count.UNIT) @ np.array(count.PATTERNS)/sides
    data = np.array([target(90,i) for i in settings],float)
    fixed_error = float(np.max(np.abs((tests-data)[::2])))
    extra = challenge(tests[1::2].tolist())
    return dict(fixed_error=fixed_error,intermediate=extra,
                flags=(["grid"] if fixed_error>.01 else [])+
                [k for k,r in extra.items() if r["worst"]>.01])
