"""Fit a common stellar spin with hard two-error optical cuts, then read the clocks."""
from collections import Counter
import json
from math import pi,radians,sin,sqrt
import sys
from unittest.mock import patch

import numpy as np
from scipy.optimize import brentq,least_squares,minimize

from rip_queue.data import sha
from rip_queue.science import evidence,verdict,work
from synthesis.consolidation.shear.summarize import collect

from . import surface as d,refit as old
from .ratio import HERE,h
from .scale import F,t,o
from . import ratio as r,scale as s

SOURCE=dict(previous=old.SOURCE,optics=d.SOURCE,files={k:sha(HERE/k) for k in
    ("matched.py","matched.md","test_matched.py","refit.json","starts.jsonl")})
STARTS={v["parameters"]["index"]:v for v in
        [json.loads(z) for z in (HERE/"starts.jsonl").read_text().splitlines()]}
ARCHIVE=json.loads((HERE/"refit.json").read_bytes())["inputs"]
SPINS=(95,100,99,90)
GRID=dict(index=list(range(100)),spin=list(SPINS))
BOXES=("brown","spectra")
C=299792.458
ORIGIN=616.9
UNIT=(0,1,2,9,10)
INSET=1.e-7


def ranges(box):
    mid,sd=old.PRIORS[box]
    return np.stack((mid-2*sd,mid+2*sd),axis=1)


def affine(bounds,v):
    a,b=bounds
    if b<=a:
        raise ArithmeticError("empty optical width")
    return a+(b-a)*v


def fraction(bounds,x):
    a,b=bounds
    return max(INSET,min(1-INSET,(x-a)/(b-a)))


def mapping(u,box,seed=None):
    """Use M1, M2 and K1 inequalities to bound K2 at every inclination."""
    (x,y,a,b,i,k)=ranges(box)
    i[1]=min(89.995,i[1])
    v=u.copy()
    if seed is not None:
        th,other=seed
        v[2]=fraction(i,th[2])
    inc=affine(i,v[2])
    speed=C*sin(radians(inc))
    factor=r.P/(2*pi*h.r.EC.T_SUN*speed**3)
    def primary(m1,m2):
        return m2/(factor*(m1+m2)**2)**(1/3)
    first=(max(k[0],primary(x[1],y[0])),min(k[1],primary(x[0],y[1])))
    if seed is not None:
        v[9]=fraction(first,th[9])
    k1=affine(first,v[9])
    def companion(m):
        return brentq(lambda z:factor*z*(k1+z)**2-m,0.,1600.,xtol=1.e-11)
    second=(max(220.,companion(x[0]),sqrt(y[0]/(factor*k1))-k1),
            min(500.,companion(x[1]),sqrt(y[1]/(factor*k1))-k1))
    if seed is not None:
        v[10]=fraction(second,other)
    k2=affine(second,v[10])
    axis=r.P*(k1+k2)/(2*pi*speed*h.r.EC.R_SUN_SECONDS)
    if seed is not None:
        v[0]=fraction(a,th[0]*axis)
        v[1]=fraction(b,th[1]*axis)
        return v
    out=v[:10].copy()
    out[[0,1,2,9]]=affine(a,v[0])/axis,affine(b,v[1])/axis,inc,k1
    return out,float(k2)


def encode(th,k,box):
    return mapping(np.r_[th,k],box,(th,k))


def decode(u,box,timing):
    th,k=mapping(u,box)
    if timing=="circular":
        th[8]=r.delay(th[9],k)
    return th,k


def residual(u,data,params,box,timing):
    th,k=decode(u,box,timing)
    resid,_=data.evaluate(th,k,params)
    return np.r_[resid,(th[9]-data.rv_centre)/data.rv_sd]


def solve(g,data,params,box,timing,theta,k,method,central=False):
    u=encode(theta,k,box)
    if central:
        u[list(UNIT)]=.5
    use=[i for i in range(11) if timing=="fitted" or i!=8]
    low=np.r_[g.LO,0.]
    high=np.r_[g.HI,1.]
    low[list(UNIT)]=INSET
    high[list(UNIT)]=1-INSET
    low=low[use]
    width=high[use]-low
    def expand(v):
        x=u.copy()
        x[use]=low+v*width
        return x
    def fun(z):
        return residual(expand(z),data,params,box,timing)
    v0=np.clip((u[use]-low)/width,1.e-6,1-1.e-6)
    if method=="trf":
        sol=least_squares(fun,v0,bounds=(0.,1.),x_scale="jac",diff_step=2.e-5,
                          ftol=2.e-9,xtol=1.e-8,max_nfev=140)
    elif method=="lbfgs":
        def objective(v):
            e=fun(v)
            return float(e@e)
        sol=minimize(objective,v0,method="L-BFGS-B",bounds=[(0,1)]*len(v0),
                     options=dict(maxiter=180,ftol=1.e-11,maxls=40,eps=1.e-7))
    else:
        raise ValueError(method)
    th,k2=decode(expand(sol.x),box,timing)
    cost,prior=old.cost(data,params,th,k2)
    if not np.isfinite(cost):
        raise ArithmeticError("invalid optical loss")
    valid=bool(np.all(th>=g.LO) and np.all(th<=g.HI) and 220<=k2<=500)
    state=h.r.b.geometry(th[9],k2,*th[:3])
    if not all(lo<=z<=hi for z,(lo,hi) in zip((*state,th[9]),ranges(box),strict=True)):
        raise ArithmeticError("optical transformation outside box")
    return dict(method=method,central=central,nfev=int(sol.nfev),status=int(sol.status),
                solver_ok=bool(sol.success),success=bool(sol.success and valid),
                cost=cost,prior=prior,theta=th.tolist(),k2=k2,
                edge=[use[j] for j,z in enumerate(sol.x) if z<1.e-5 or z>1-1.e-5])


def choose(g,data,params,rec,spin,box,timing,previous):
    theta=np.array(previous["theta"])
    k=previous["k2"]
    trials=[]
    if spin==100:
        cost,pen=old.cost(data,params,theta,k)
        if abs(cost-previous["cost"])>1.e-4:
            raise ArithmeticError("archived optical objective changed")
        trials.append(dict(method="old",cost=cost,prior=pen,success=previous["eligible"],
                           theta=theta.tolist(),k2=k))
    # Fit every new surface and check even successful original fits in new coordinates.
    for central in (False,True):
        trials.append(solve(g,data,params,box,timing,theta,k,"trf",central))
    if (not previous["eligible"] or rec["name"].startswith("nominal/") or
            not all(t["success"] for t in trials)):
        trials.append(solve(g,data,params,box,timing,theta,k,"lbfgs"))
    valid=[j for j,z in enumerate(trials) if z["success"]]
    pick=min(valid,key=lambda j:trials[j]["cost"],default=None)
    return dict(old_ok=previous["eligible"],trials=trials,pick=pick)


def optical(g,index,spin):
    rec=s.RECORDS[index]
    hist=STARTS[index]
    if (hist["job"] not in ARCHIVE or hist["parameters"]["law"]!="blind" or
            (rec["name"],rec["fold"])!=(hist["name"],hist["fold"])):
        raise ValueError("unmatched optical record")
    data,held,params,meta=old.train(g,rec)
    fits={}
    with d.surface(g,(spin,spin)):
        for mode in old.SHIFTS:
            for box in BOXES:
                tag=mode+"/"+box
                item=choose(g,data,params,rec,spin,box,mode,hist["attempts"][tag])
                if meta and item["pick"] is not None:
                    best=item["trials"][item["pick"]]
                    z=r.residual(data,held,params,best["theta"],best["k2"])
                    item.update(residual=z.tolist(),held_loss=float(z@z))
                fits[tag]=item
    return dict(name=rec["name"],fold=rec["fold"],spin=spin,meta=meta,results=fits)


def read_clock(theta,k2,spin):
    state=[float(v) for v in h.r.b.geometry(theta[9],k2,*theta[:3])]
    z=h.a.unrestricted(state)
    masses=[z["m1"],z["m2"]]
    radii=[z["r1"],z["r2"]]
    freq=[h.frequency(*pair) for pair in zip(masses,radii)]
    f=sum(k*v for k,v in zip(t.K,t.feedback(*masses,*radii)))
    ratio=F(spin,100)
    lag=1-ratio
    gr=-z["reference"]/(1-ratio*f)
    mag=dict(prompt=gr,frozen=gr*t.power(masses,freq,[F(1)]*2),
             transport=gr*t.power(masses,freq,[lag]*2))
    rates={k:t.rate(v) for k,v in mag.items()}
    plain=o.speed(theta[9],k2,*theta[:3])
    prompt=plain["G"]/(1-spin*.01*plain["feedback"])
    for law,phase in (("prompt",None),("frozen",1.),("transport",float(lag))):
        power=1. if phase is None else t.direct(state,[phase]*2)
        if abs(prompt*power+rates[law]["signed"])>1.e-9:
            raise ArithmeticError("independent clock evaluation")
    return dict(state=state,rates=rates,heat=t.heat(masses,mag["transport"],[lag*ratio]*2))


def score_frozen(row):
    forecast={}
    for tag,item in row["results"].items():
        if item["pick"] is None:
            continue
        best=item["trials"][item["pick"]]
        z=read_clock(best["theta"],best["k2"],row["spin"])
        z["at95"]=read_clock(best["theta"],best["k2"],95) if row["spin"]!=95 else None
        values=[]
        for trial in item["trials"]:
            if trial["success"] and trial["cost"]<=best["cost"]+1:
                th,k=trial["theta"],trial["k2"]
                u=o.speed(th[9],k,*th[:3])
                state=h.r.b.geometry(th[9],k,*th[:3])
                power=t.direct(state,[1-row["spin"]*.01]*2)
                values.append(-u["G"]*power/(1-row["spin"]*.01*u["feedback"]))
        z["near_optima"]=[min(values),max(values)]
        forecast[tag]=z
    return forecast


def score():
    data,ids=collect("j0651-matched-trials",GRID,lambda v:v["sources"]==SOURCE)
    counts,full,groups={},{},{}
    for (i,p),rec in data.items():
        row=rec["row"]
        base=s.RECORDS[i]
        if (row["name"],row["fold"],row["spin"])!=(base["name"],base["fold"],p):
            raise ArithmeticError("wrong archive row")
        stage="full" if row["fold"]=="all" else "fold"
        _,pix,model=row["name"].split("/")
        for tag,item in row["results"].items():
            key="/".join([stage,pix,model,str(p),tag])
            tally=counts.setdefault(key,Counter())
            tally["total"]+=1
            if not item["old_ok"]:
                tally["previously_ineligible"]+=1
            if item["pick"] is None:
                continue
            tally["eligible"]+=1
            if not item["old_ok"]:
                tally["restored"]+=1
            best=item["trials"][item["pick"]]
            z=rec["clock"][tag]
            rates=z["rates"]
            for law,y in rates.items():
                if y["passes"]["eclipses2"]:
                    tally[law]+=1
                if y["passes"]["survey"]:
                    tally["survey_"+law]+=1
            if rates["prompt"]["passes"]["eclipses2"] and rates["transport"]["passes"]["eclipses2"]:
                tally["shared"]+=1
            if rates["transport"]["eleven"]<=19.68:
                tally["eleven_pass"]+=1
            if min(z["heat"]["updated"])>=0:
                tally["heat"]+=1
            if z["at95"] and z["at95"]["rates"]["transport"]["passes"]["eclipses2"]:
                tally["transport95"]+=1
            if z["near_optima"][1]-z["near_optima"][0]>.046:
                tally["spread_over_two_errors"]+=1
            if stage=="full":
                full[row["name"]+"/"+str(p)+"/"+tag]=dict(k1=best["theta"][9],k2=best["k2"],
                    cost=best["cost"],method=best["method"],state=z["state"],near=z["near_optima"],
                    rates={k:v["signed"] for k,v in rates.items()},heat=z["heat"],
                    at95=z["at95"]["rates"]["transport"]["signed"] if z["at95"] else None)
    for name in sorted({v["name"] for v in s.RECORDS}):
        rows=[(i,rec) for i,rec in enumerate(s.RECORDS) if rec["name"]==name and rec["fold"]!="all"]
        for tag in data[0,95]["row"]["results"]:
            pieces=[]
            for i,rec in rows:
                meta=data[i,100]["row"]["meta"]
                piece=dict(name=name,fold=rec["fold"],meta=meta,res={})
                for p in SPINS:
                    row=data[i,p]["row"]
                    if row["meta"]!=meta:
                        raise ArithmeticError("different exposures")
                    val=row["results"][tag]
                    if val["pick"] is not None:
                        piece["res"][p]=val["residual"]
                pieces.append(piece)
            common=set.intersection(*(set(q["res"]) for q in pieces))
            for q in pieces:
                q["res"]={k:q["res"][k] for k in common}
            sample=r.join(pieces)
            groups[name+"/"+tag]={p:r.paired(sample,100,p) if {100,p}<=common
                                  else dict(incomplete=True) for p in SPINS if p!=100}
    return dict(sources=SOURCE,inputs=ids,counts=counts,full=full,groups=groups)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="controls":
        evidence("controls",dict(sources=SOURCE,tests=r.tests("test_matched"),
                                 regressions=old.checks()))
    elif action=="trials":
        par=dict(index=int(args[0]),spin=int(args[1]))
        g=r.fits.model()
        with patch.object(g.orbit,"forecast",side_effect=AssertionError("clock leakage")), \
             patch.object(r,"evaluate",side_effect=AssertionError("clock leakage")):
            row=optical(g,**par)
        evidence("optical",dict(parameters=par,row=row))
        sealed=work()/"evidence"/"optical.json"
        digest=sha(sealed)
        row=json.loads(sealed.read_bytes())["row"]
        clock=score_frozen(row)
        if sha(sealed)!=digest:
            raise ArithmeticError("optical fit modified")
        # Retain training details only in the sealed evidence file.
        for item in row["results"].values():
            if item["pick"] is not None:
                item["trials"]=[item["trials"][item["pick"]]]
                item["pick"]=0
            else:
                item["trials"]=[]
        evidence("reading",dict(parameters=par,sources=SOURCE,optical_sha=digest,row=row,clock=clock))
    elif action=="score":
        evidence("summary",score())
    verdict("diagnostic")
