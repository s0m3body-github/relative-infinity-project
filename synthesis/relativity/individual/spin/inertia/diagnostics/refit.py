"""Separate an eclipse-blind prediction from timing-conditioned fits on held orbits."""
from collections import Counter
import io
import sys
import unittest
from unittest.mock import patch
import numpy as np
from scipy.optimize import least_squares

from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import profile
from . import ratio as r
from .ratio import HERE,s,h

SOURCE=dict(previous=r.SOURCE,files={str(p):sha(p) for p in
          (HERE/"refit.py",HERE/"refit.md",HERE/"test_refit.py",profile.HERE/"calibrations.jsonl")})
LAWS=("blind",*r.o.LAWS)
SHIFTS=("fitted","circular")
BOXES=("loose","brown","spectra")
GRID=dict(index=list(range(100)),law=list(LAWS))
CENTRE=616.9
PRIORS={k:np.asarray(v,dtype=float).T for k,v in h.BOXES.items()}


def convert(x,law,timing):
    th=np.array(x[:10],dtype=float)
    k2=float(x[10])
    if law!="blind":
        th[9]=CENTRE
        multiplier=(r.GOAL/r.magnitude(th,k2,law))**.2
        th[9]*=multiplier
        k2*=multiplier
    if timing=="circular":
        th[8]=r.delay(th[9],k2)
    return th,k2


def objective(x,data,params,law,timing,box):
    th,k2=convert(x,law,timing)
    resid,_=data.evaluate(th,k2,params)
    extra=[(th[9]-data.rv_centre)/data.rv_sd,
           100*max(0.,220-k2,k2-500),100*max(0.,350-th[9],th[9]-910)]
    if box!="loose":
        mu,sd=PRIORS[box]
        state=h.r.b.geometry(th[9],k2,*th[:3])
        extra.extend(100*np.maximum(0.,np.abs((np.r_[state,th[9]]-mu)/sd)-1.99))
    return np.r_[resid,extra]


def fit(g,data,params,rec,law,timing,box):
    x=np.r_[rec["theta"],rec["k2"]]
    if law!="blind":
        # A ratio near the measured mass range. Keep all other shape inputs.
        x[9]=CENTRE
        x[10]=332. if law!="frozen" else 342.
    vary=[*range(8)]
    if timing=="fitted":
        vary.append(8)
    if law=="blind":
        vary.append(9)
    vary.append(10)
    ratio_limits=(220.,500.) if law=="blind" else (160.,600.)
    lo=np.r_[g.LO,ratio_limits[0]][vary]
    hi=np.r_[g.HI,ratio_limits[1]][vary]
    def expand(v):
        full=x.copy()
        full[vary]=v
        return full
    def loss(v):
        return objective(expand(v),data,params,law,timing,box)
    start=np.clip(x[vary],lo+1.e-6,hi-1.e-6)
    sol=least_squares(loss,start,bounds=(lo,hi),x_scale=np.r_[g.SCALE,30.][vary],
                      diff_step=1.5e-5,ftol=1.5e-8,xtol=1.5e-7,max_nfev=100)
    th,k=convert(expand(sol.x),law,timing)
    status=dict(success=bool(sol.success),status=int(sol.status),message=sol.message,
                nfev=int(sol.nfev),at_bound=[vary[i] for i,v in enumerate(sol.active_mask) if v],
                objective=float(sol.fun@sol.fun),optimality=float(sol.optimality))
    return th,k,status


def train(g,rec):
    if rec["fold"]!="all":
        return r.instrument(g,rec)
    setting,radius,shape=rec["name"].split("/")
    data,best=profile.calibration(g,setting,int(radius),shape)
    if rec["theta"]!=best["theta"] or rec["k2"]!=best["k2"]:
        raise ValueError("unmatched full fit")
    return data,np.zeros(len(data.use),bool),r.fits.variant(setting,shape),{}


def cost(data,params,th,k2):
    resid,_=data.evaluate(th,k2,params)
    penalty=float(((th[9]-data.rv_centre)/data.rv_sd)**2)
    return float(resid@resid+penalty),penalty


def trial(g,index,law):
    rec=s.RECORDS[index]
    data,held,params,meta=train(g,rec)
    th0=np.array(rec["theta"])
    k0=rec["k2"]
    loss0,_=cost(data,params,th0,k0)
    if abs(loss0-rec["chi2"])>1.e-4:
        raise ArithmeticError(f"baseline mismatch {loss0} {rec['chi2']}")
    if meta:
        e=r.residual(data,held,params,th0,k0)
        if abs(e@e-rec["loss"])>1.e-5:
            raise ArithmeticError("archived held loss")
    results={}
    for clock in SHIFTS:
        for box in BOXES:
            tag=clock+"/"+box
            if (law,tag)==("blind","fitted/loose"):
                # Reuse the archived unconditioned fit.
                th,k,solver=th0,k0,dict(success=True,archived=True,at_bound=rec["at_bound"])
            else:
                th,k,solver=fit(g,data,params,rec,law,clock,box)
            loss,prior=cost(data,params,th,k)
            if not np.isfinite(loss):
                raise ValueError("nonfinite cost")
            point=r.evaluate(th,k)
            if law!="blind" and abs(point["rates"][law]["signed"]+r.GOAL)>1.e-8:
                raise ArithmeticError("fifth power projection")
            domain=bool(220<=k<=500 and 350<=th[9]<=910)
            ok=bool(solver["success"] and domain and
                    (box=="loose" or not point["failed"][box]))
            entry=dict(theta=th.tolist(),solver=solver,point=point,domain=domain,eligible=ok,
                       cost=loss,change=loss-loss0,primary_penalty=prior)
            if meta:
                residual=r.residual(data,held,params,th,k)
                entry.update(residual=residual.tolist(),held_loss=float(residual@residual))
            results[tag]=entry
    return dict(name=rec["name"],fold=rec["fold"],law=law,original=loss0,meta=meta,
                results=results)


def compare(records):
    # Every subtraction uses the same exposures and weights, including across clocks.
    rows=[]
    eligible={}
    for fold in range(4):
        base=records[fold,"blind"]["meta"]
        row=dict(fold=fold,meta=base,res={},name=records[fold,"blind"]["name"])
        for law in LAWS:
            record=records[fold,law]
            if record["meta"]!=base:
                raise ArithmeticError("unmatched exposures")
            for key,fitrow in record["results"].items():
                name=key+"/"+law
                row["res"][name]=fitrow["residual"]
                eligible[name]=eligible.get(name,True) and fitrow["eligible"]
        rows.append(row)
    sample=r.join(rows)
    out={}
    def contrast(label,a,b):
        if eligible[a] and eligible[b]:
            out[label]=r.paired(sample,a,b)
        else:
            out[label]=dict(incomplete=[k for k in (a,b) if not eligible[k]])
    for box in BOXES:
        for clock in SHIFTS:
            key=clock+"/"+box+"/"
            for a,b in (("blind","prompt"),("blind","transport"),("blind","frozen"),
                        ("prompt","transport"),("transport","frozen")):
                contrast(key+b+"-"+a,key+a,key+b)
        for law in LAWS:
            name=box+"/"+law
            contrast("delay/"+name,"fitted/"+name,"circular/"+name)
    return out


def checks():
    n=r.tests("test_refit")
    suite=unittest.defaultTestLoader.loadTestsFromNames(
         ["simulator.test_"+k for k in ("j0651_quadrature","j0651_secondary","j0651_scale",
                                         "binary_impedance","eclipse_shape")])
    stream=io.StringIO()
    result=unittest.TextTestRunner(stream=stream).run(suite)
    if not result.wasSuccessful():
        raise ValueError(stream.getvalue()[-1800:])
    return dict(new=n,original=result.testsRun,skipped=len(result.skipped))


def score():
    data,ids=collect("j0651-refit-trials",GRID,lambda v:v["sources"]==SOURCE)
    tests=data[0,"blind"]["checks"]
    rows=[data[i,l]["row"] for i in GRID["index"] for l in LAWS]
    groups={}
    for name in sorted({v["name"] for v in rows}):
        records={(v["fold"],v["law"]):v for v in rows if v["name"]==name}
        if len(records)!=20:
            raise ValueError("geometry grid")
        groups[name]=compare(records)
    counts={}
    for v in rows:
        stage="full" if v["fold"]=="all" else "fold"
        _,pixel,shape=v["name"].split("/")
        for tag,z in v["results"].items():
            key="/".join([stage,pixel,shape,v["law"],tag])
            record=counts.setdefault(key,Counter())
            record["total"]+=1
            if not z["solver"]["success"]:
                record["optimizer_failed"]+=1
            if not z["eligible"]:
                continue
            record["eligible"]+=1
            for law,y in z["point"]["rates"].items():
                if y["passes"]["eclipses2"]:
                    record[law]+=1
            if all(z["point"]["rates"][law]["passes"]["eclipses2"]
                   for law in ("prompt","transport")):
                record["shared"]+=1
    # Detailed per-exposure records remain in each signed parent.
    full={v["name"]+"/"+v["law"]:{tag:dict(k1=z["point"]["k1"],k2=z["point"]["k2"],
          shift=z["theta"][8],eligible=z["eligible"],converged=z["solver"]["success"],
          cost=z["change"],failed=z["point"]["failed"],
          rates={k:a["signed"] for k,a in z["point"]["rates"].items()})
          for tag,z in v["results"].items()} for v in rows if v["fold"]=="all"}
    return dict(sources=SOURCE,inputs=ids,tests=tests,groups=groups,counts=counts,full=full)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="trials":
        par=dict(index=int(args[0]),law=args[1])
        report=checks() if par==dict(index=0,law="blind") else None
        g=r.fits.model()
        with patch.object(g.orbit,"forecast",side_effect=AssertionError("decay leakage")):
            row=trial(g,**par)
        evidence("reading",dict(parameters=par,sources=SOURCE,row=row,checks=report))
    elif action=="score":
        evidence("summary",score())
    verdict("diagnostic")
