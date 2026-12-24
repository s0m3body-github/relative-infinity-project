"""Select J1757 histories on the six-year timing fit before evaluating later data."""
from functools import lru_cache
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import (tracks as t, shared, beam, composite as m, epochs as e, weighting,
               drift_transfer as dt, tied, singha, schedule as s, refit)

STEPS = 129
# Earlier TCB ephemeris in build/double-action/archive.par, referenced to MJD 58499.
PM = np.array([-4.4835123554321566,-.5388327744192675])
ARCHIVE_SPIN = (46.517616625667093717,-5.6852471573866657505e-15)
BASE = np.array([2.2378078502108798,.60581737390281,.18353783162593917,10.364969342097365])
GAL = (0,3,4)
DOMAINS = ("envelope","8.5","13.85",*e.MARKERS)
AXIS = [*e.MARKERS,*(i/20 for i in range(148,392))]
PICK = ("archived","projected","coarse")


def grid(solution, steps=STEPS):
    sign,angle,da,phi,dp = e.e.ANGLES[solution]
    x,y,z = np.array(list(product((-2,0,2),(-2,0,2),np.linspace(-2,2,steps)))).T
    return dict(sign=sign,delta=np.radians(angle+x*da),phase=np.radians(phi+y*dp),
                zeta=.905+.009*z)


def physical(p,name,I,u,spin=None):
    x,ecc,pb,omdot = BASE[:,None] + t.UNIT[[2,3,4,7],None]*u[:,[2,3,4,7]].T
    state = dict(p,x=x,ecc=ecc,period=pb*86400,advance=omdot)
    if spin is not None: state["spin_calibration"] = spin
    q = e.e.solve(state,name,I)
    q.update(projected=x,eccentricity=ecc,period=pb*86400)
    return q,beam.coefficients(q).reshape(len(x),-1)


def arrivals(history,u,setting):
    q,co = history
    g,f = refit.galaxy(setting)
    rate = q["decay"]+g+f*np.sum((PM+u[:,:2])**2,axis=1)
    # First eight columns are offsets from the early parameter file. Do not
    # infer them by mapping backward from the later orbit.
    v = np.column_stack((u,q["gamma"]-3587.209208010151,q["observed"],
                         q["zeta"]-.9051824950325559,q["h3"]-5.104201079104066,
                         rate+5293.803200736545,co,np.ones(len(rate))))
    return q,rate,v


@lru_cache(None)
def adjustment():
    r = t.load()["main"]
    return -np.linalg.solve(r[:8,:8],r[:8,8:]).T


def proposal(v):
    scale = 2*shared.ERROR[:8]
    return np.clip(v[:,8:]@adjustment(),-scale,scale)


def pick(values,stride):
    if not np.isfinite(values).all(): raise ValueError("nonfinite training loss")
    # Take every other shape within each of the nine spin settings.
    if stride==1: return int(values.argmin())
    cols = STEPS if len(values)==9*STEPS else len(values)
    ids = np.arange(len(values)).reshape(-1,cols)[:,::stride].ravel()
    return int(ids[values[ids].argmin()])


def training(law,shape,radius,solution,axis=AXIS,forces=None,spin=None):
    inertia,err = e.stellar_table(law,shape,radius)
    p = grid(solution)
    zeros = np.zeros((len(p["zeta"]),8))
    # Store only minima of the early-data score. No later test inputs are
    # loaded by this search. The reducer reconstructs the selected states.
    selected = {}
    forces = list(e.e.MODELS) if forces is None else forces
    for j,name in enumerate(forces):
        fixed = physical(p,name,inertia,zeros,spin)
        for i,d in enumerate(axis):
            domains = ["envelope"]
            if str(d) in DOMAINS: domains.append(str(d))
            for gal in GAL:
                setting = (d,gal)
                _,_,base = arrivals(fixed,zeros,setting)
                u = proposal(base)
                _,_,fit = arrivals(physical(p,name,inertia,u,spin),u,setting)
                losses = {label:t.stat(matrix,t.load()["main"]) for label,matrix in
                          (("archived",base),("projected",fit))}
                for label in PICK:
                    loss = losses["projected" if label=="coarse" else label]
                    ix = pick(loss,2 if label=="coarse" else 1)
                    for domain in domains:
                        key = f"{name}/{gal}/{domain}/{label}"
                        if key not in selected or loss[ix]<selected[key][0]:
                            selected[key] = [float(loss[ix]),d,ix]
            if i%10==0 or i+1==len(axis):
                m.report(10+j*len(axis)+i,9+len(forces)*len(axis),"rank on early arrivals only")
    return dict(key=[law,shape,radius,solution],steps=STEPS,error=err,selected=selected,spin=spin)


def evaluate(q,rate,v,i):
    one = {k:a[i:i+1] if isinstance(a,np.ndarray) else a for k,a in q.items()}
    w = v[i:i+1]
    co = s.coefficients(one)
    r = rate[i:i+1]
    later_u = t.displacement(w[:,:8],t.origin(r))
    earlier = (shared.prediction(w)+shared.OFFSET)/shared.ERROR
    # All quantities below are outcomes. Nothing is re-selected.
    scores = {k:max(float(t.stat(w,a)[0]) for a in matrices.values())
              for k,matrices in weighting.load().items() if k in ("sharedF1","sharedF4")}
    early = {k:float(t.stat(w,R)[0]) for k,R in t.load().items()}
    later = {}
    for key in m.PROBES:
        obs = s.load()[key]
        bias = co@np.asarray(obs["effect"]).T
        free = one["gamma"]+bias[:,6]
        theta = one["observed"]+bias[:,7]
        fixed = free+obs["slope"]*theta
        motion = later_u+m.control(bias)
        residual = np.array([(free[0]-3593.1)/3.3,(fixed[0]-3586.)/.9,(theta[0]-5.)/2.3,
                             (one["h3"][0]+bias[0,9]-4.97)/.12,
                             (one["zeta"][0]+bias[0,8]-.911)/.006,
                             (r[0]+bias[0,10]+5282.)/2])
        inside = bool(singha.classify(theta,free)[0]>0)
        passed = inside and np.max(abs(residual))<=2 and np.max(abs(motion))<=2+1e-7
        later[key] = dict(free=float(free[0]),fixed=float(fixed[0]),theta=float(theta[0]),
                          z=residual.tolist(),elements=motion[0].tolist(),inside=inside,passed=bool(passed))
    # The diagnostic drops a duplicate final row. Supply an explicit duplicate.
    visits = dt.compare(np.repeat(w,2,axis=0),np.repeat(co,2,axis=0),
                        np.ones(2,bool),np.ones(2,bool),0,worked=True)
    visits.pop("eligible")
    first = np.max(abs(earlier))<=2 and scores["sharedF1"]<=tied.LIMIT
    orbit = tied.later(one)[0] and abs(r[0]+5282)<=4 and np.max(abs(later_u))<=2
    measured = all(o["passed"] for o in later.values())
    held = visits["screen"]<=0 and np.max(visits["moving"])<=0
    return dict(earlier_z=earlier[0].tolist(),early_scores=early,noise=scores,
                projected=v[i,:8].tolist(),rate=float(r[0]),later_controls=later_u[0].tolist(),
                physical={k:float(one[k][0]) for k in ("a","b","gamma","zeta","observed","i38","phase","delta")},
                later=later,visits=visits,checks=[bool(z) for z in (first,orbit,measured,held)])


def winner(packets,tag):
    # Ties use lexical order of the physical keys, independent of job order.
    return min((a["selected"][tag][0],tuple(a["key"]),*a["selected"][tag][1:]) for a in packets)


def reduce(packets,spin=None):
    todo = {(*abc,k) for abc in e.stars.GRID for k in e.e.ANGLES}
    keys = {f"{name}/{g}/{domain}/{label}" for name,g,domain,label in
            product(e.e.MODELS,GAL,DOMAINS,PICK)}
    rows = []
    for params,files in packets:
        a = files["rank.json"]
        if a.get("spin") != (list(spin) if spin else None):
            raise ValueError("wrong spin calibration")
        key = tuple(params[k] for k in ("law","shape","radius","solution"))
        if key not in todo or tuple(a["key"])!=key or a["steps"]!=STEPS or set(a["selected"])!=keys:
            raise ValueError("unexpected physical cell")
        todo.remove(key)
        rows.append(a)
    if todo: raise ValueError("missing training result")
    # Freeze all winners before any evaluation of a later observable.
    plan = {key:winner(rows,key) for key in sorted(keys)}
    @lru_cache(None)
    def table(law,shape,radius):
        return e.stellar_table(law,shape,radius)[0]
    out = {}
    for label,(loss,cell,d,ix) in plan.items():
        name,gal,domain,mode = label.split("/")
        law,shape,radius,k = cell
        p = grid(k)
        zeros = np.zeros((len(p["zeta"]),8))
        I = table(law,shape,radius)
        base = arrivals(physical(p,name,I,zeros,spin),zeros,(d,int(gal)))
        if mode=="archived":
            sel = base
        else:
            u = proposal(base[-1])
            sel = arrivals(physical(p,name,I,u,spin),u,(d,int(gal)))
        record = evaluate(*sel,ix)
        np.testing.assert_allclose(record["early_scores"]["main"],loss,atol=1e-5,rtol=1e-8)
        out[label] = dict(key=cell,loss=loss,distance=d,index=ix,**record)
    return dict(winners=out,order=["earlier","orbit","estimators","visits"],
                modes=dt.MODES,folds=dt.FOLDS,steps=STEPS,spin=spin)


if __name__=="__main__":
    spin = ARCHIVE_SPIN if sys.argv[-1]=="archive-spin" else None
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("action-early-spin" if spin else "action-early-selection")
        evidence("readings",dict(reduce(packets,spin),inputs=hashes))
    else:
        from . import test_early_selection
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_early_selection)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("selection controls")
        if sys.argv[1]=="check":
            evidence("checks",training("stress","smooth",120,4,axis=["NE2001",8.5,13.85],forces=["alternate","reference"],spin=spin))
        else:
            evidence("rank",training(sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),spin=spin))
    verdict("diagnostic")
