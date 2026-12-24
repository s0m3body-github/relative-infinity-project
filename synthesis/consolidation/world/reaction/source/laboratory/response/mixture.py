"""Dual checks for every radius and its mixtures in two finite experiments."""
from itertools import product
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import linprog
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import transfer

HERE = Path(__file__).parent
FILES = ("mixture.md","mixture.py","test_mixture.py")
SOURCES = transfer.SOURCES|{k:sha(HERE/k) for k in FILES}
EDGES = 1/(1/1.024+.005*np.arange(4064,-2,-1))
MM = EDGES[1:-1]*1000
MESH = {"first":((160,6),(44,40)),"second":((288,12),(84,80))}
SPECIAL = ("tests","prior","original")
GRID = dict(part=[*SPECIAL,*(f"{m}_f_{i}" for m,i in product(MESH,range(8))),
                  *(f"{m}_s_{i}_{j}" for m,i,j in product(MESH,range(6),range(3)))])
ROUND = 2.e-8
D = transfer.ARCHIVE
OPTS = dict(primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9)


def guard(c):
    diff = np.maximum(0.,np.diff(c,n=2,axis=-1))
    return (diff[...,1:]+diff[...,:-1])/4+ROUND


def single(x,err,y,e):
    # For A>0 we need A max(p) >= y-e and A min(p) <= y+e on the same interval.
    low = np.minimum(x[:,1:],x[:,:-1])-err
    high = np.maximum(x[:,1:],x[:,:-1])+err
    m = np.vstack((low,-high))
    b = np.r_[y+e,e-y][:,None]
    r = b/np.where(m==0,1.,m)
    good = np.all((m!=0)|(b>=0),axis=0)
    lower = np.where(m<0,r,-np.inf).max(axis=0)
    upper = np.where(m>0,r,np.inf).min(axis=0)
    return np.flatnonzero(good&(upper>0)&(lower<=upper))


def bound(x,err,y,e):
    size = len(y)
    z = np.vstack((-x,x))
    rhs = np.r_[e-y,e+y]
    result = linprog(np.ones(x.shape[1]),A_ub=z,b_ub=rhs,method="highs",options=OPTS)
    out = dict(feasible=bool(result.success))
    if result.success:
        m = result.ineqlin.marginals
        u = m[size:]-m[:size]
        selected = np.flatnonzero(result.x>0)
        prediction = x@result.x
        out.update(strength=float(result.fun),index=selected.tolist(),
                   weights=result.x[selected].tolist(),residual=(prediction-y).tolist(),
                   violation=float(max(0.,max(abs(prediction-y)-e))))
    else:
        assert result.status==2,result.message
        # Find a separating direction with bounded L1 norm even for an empty cone.
        dual = linprog(rhs,A_ub=np.vstack((-z.T,np.ones(2*size))),
                       b_ub=np.r_[np.zeros(x.shape[1]),1.],method="highs",options=OPTS)
        assert dual.success
        u = dual.x[:size]-dual.x[size:]
    lhs = float(u@y-abs(u)@e)
    dots = u@x
    margin = abs(u)@err
    chord = np.maximum(dots[:-1],dots[1:])+margin
    ub = float(max(chord))
    out.update(dual=u.tolist(),lhs=lhs,upper=ub,necessary=lhs/ub if ub>0 else None,
               excludes_unit=bool(lhs>ub),peak=int(chord.argmax()),maximum_knot=float(max(dots)),
               interpolation=float(max(margin)))
    return out


def run(k):
    if k=="original":
        return transfer.run("original")
    if k in ("tests","prior"):
        suites = ("test_mixture",) if k=="tests" else ("test_distance","test_transfer","test_horizontal")
        tests = unittest.defaultTestLoader.loadTestsFromNames([__package__+"."+s for s in suites])
        p = unittest.TextTestRunner().run(tests)
        return dict(ok=p.wasSuccessful(),tests=p.testsRun)
    mesh,exp,i,*rest = k.split("_")
    gs,gf = MESH[mesh]
    def trial(absolute):
        if exp=="f":
            row = transfer.layer(int(i),*gf,EDGES,absolute,())
            return np.sum(row["values"],axis=0).tolist()
        q = transfer.d.tallies("corrected",int(i),int(rest[0]),gs,EDGES,absolute)
        return q["prefix"]
    return dict(signed=trial(False),absolute=trial(True))


def stack(data,m,absolute):
    key = "absolute" if absolute else "signed"
    series = []
    for i in range(6):
        w,u,l = [np.array(data[f"{m}_s_{i}_{j}"][key]) for j in range(3)]
        series.extend((w,u,l,w+(1 if absolute else -1)*(u+l)/2))
    series.append(np.sum([data[f"{m}_f_{i}"][key] for i in range(8)],axis=0))
    return np.array(series)


def assess(s,c):
    prior = D["results"]["corrected"]
    y,se = np.array([[r["observed"],np.hypot(r["se"],r["local_position_se"])]
                     for r in D["standard"]["nominal"]]).T
    pred,sigma = transfer.analyse.published_transfer()
    nominal = float(s[-1,-2])
    cases = (("published",pred,.000007,sigma),
             ("constant",pred,pred-nominal,sigma),
             ("nominal",nominal,0.,transfer.analyse.STAT_ERROR))
    results = {}
    error = guard(c)
    for name,p,offset,unc in cases:
        model = np.r_[prior["phase"],p-offset][:,None]-s[:,1:-1]
        obs = np.r_[y,transfer.analyse.MEASURED-offset]
        half = 2*np.r_[se,unc]
        for group,idx in (("upper",[21]),("primary",prior["required"]),("all",list(range(24)))):
            pick = [*idx,24]
            args = (model[pick],error[pick],obs[pick],half[pick])
            row = bound(*args)
            ids = single(*args)
            row.update(rows=pick,mm=MM[row.get("index",[])].tolist(),
                       peak_mm=MM[row["peak"]:row["peak"]+2].tolist(),
                       possible_single=len(ids),example_single=MM[ids[:3]].tolist())
            results[name+"/"+group] = row
    return dict(cases=results,convexity=float(np.min(np.diff(c,n=2,axis=1))),
                guard_max=error.max(axis=1).tolist(),nominal=nominal,
                max_weight=float(np.max(c)))


def compare():
    data,digests = collect("world-mixture-run",GRID,lambda q:q["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = {k:rows[k] for k in SPECIAL}
    flags = [k for k,q in tests.items() if not q["ok"]]
    report = {}
    trials = []
    for mesh in MESH:
        s,c = [stack(rows,mesh,absolute) for absolute in (False,True)]
        q = assess(s,c)
        if q["convexity"] < -ROUND or abs(q["nominal"]-.54662959)>1.e-7:
            flags.append(mesh+"/quadrature")
        for key,z in q["cases"].items():
            if z.get("violation",0)>1.e-7:
                flags.append(mesh+"/"+key)
        report[mesh] = q
        trials.append(s)
    delta = np.max(abs(trials[1]-trials[0]),axis=1)
    if max(delta)>2.e-5:
        flags.append("refine")
    return dict(tests=tests,inputs=digests,sources=SOURCES,flags=flags,mm=[float(MM[0]),float(MM[-1])],
                knots=len(MM),rounding=ROUND,mesh=MESH,max_change=delta.tolist(),results=report)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
