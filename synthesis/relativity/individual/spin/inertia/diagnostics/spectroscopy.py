"""Trace velocity fits through phase convention, exposure integration and error handling."""
import csv
from fractions import Fraction as F
import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import least_squares,brentq,minimize_scalar

from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from itertools import product
from rip_queue.parallel_reductions import parents
from gravity.compact_binary.j0651.secondary.scale import velocities as previous
from .. import survey

HERE=Path(__file__).parent
SRC=[HERE/p for p in ("spectroscopy.py","test_spectroscopy.py","spectroscopy.md","elm.tsv")]
SRC += [previous.DATA/f"mmt-{k}.csv" for k in ("2011","2012")]
SRC += [previous.DATA.parent/"results"/"velocities.json",HERE.parent/"hermes-velocity.json",
        Path(previous.__file__)]
SOURCE={f.name:sha(f) for f in SRC}
ARCHIVE=json.loads(SRC[-3].read_bytes())
EXAMPLES=json.loads(SRC[-2].read_bytes())
with (HERE/"elm.tsv").open() as fp:
    ELM,=csv.DictReader(fp,delimiter="\t")
DURATIONS=dict(early_120s=120,early_135s=135,early_150s=150,later_90s=90)
PERIODS=dict(early=previous.PERIOD,photo=765.206543,catalogue=float(ELM["Per"])*86400)
MODELS=["common","zeros","phases","both"]
WEIGHTS=["quoted","extra15","estimated","equal"]
SAMPLERS=["gaussian","exposure","orbit","shifted"]
FITS=dict(model=MODELS,clock=list(PERIODS),weight=WEIGHTS)
SIMS=dict(weight=WEIGHTS[:3],noise=SAMPLERS,chunk=list(range(10)))
REPAIR={("early","estimated"),("catalogue","extra15"),*(("photo",w) for w in WEIGHTS)}
OLD={**SOURCE,"spectroscopy.py":"27b76dea66142120fe558031be278dca3fde10a2ecba543828e289a94e89aae0",
     "test_spectroscopy.py":"02c18b18593632faf12c0bcd36fa229d5454bd77362d6de22f5e52cc0de2f133"}
CUTS=dict(adopted=("616.9","5.0"),slides=("617.9","5.8"),
          catalogue=(ELM["K"].strip(),ELM["e_K"].strip()))


def read(year):
    return np.loadtxt(previous.DATA/f"mmt-{year}.csv",delimiter=",",skiprows=1).T


T,V,ERR=read("2012")
DAY=T.astype(int)


def gates():
    out={}
    gr=EXAMPLES["results"]["old-adopted-1"]["examples"]["zero"]["prompt"]["k1"]
    for name,(m,sd) in CUTS.items():
        low,hi=F(m)-2*F(sd),F(m)+2*F(sd)
        out[name]=dict(edges=[float(low),float(hi)],contains_gr=low<=F(gr)<=hi,
                       excluded={k:F(z,EXAMPLES["unit"])>hi
                                 for k,z in EXAMPLES["thresholds96"].items()})
    return out


def design(t,p,h=90):
    angle=(t-T[0])*86400*(2*np.pi/p)
    amp=np.sinc(h/p)
    return np.column_stack([np.ones(len(t)),amp*np.sin(angle),amp*np.cos(angle)])


def fit(t,v,err,day,p,model,h=90,trace=None):
    _,idx=np.unique(day,return_inverse=True)
    zero=idx if model in ("zeros","both") else 0*idx
    group=idx if model in ("phases","both") else 0*idx
    nz,ng=int(zero.max()+1),int(group.max()+1)
    a=np.sinc(h/p)
    arg=(t-t[0])*86400*(2*np.pi/p)
    loc=[]
    for j in range(ng):
        m=group==j
        z=np.column_stack([np.ones(sum(m)),a*np.sin(arg[m]),a*np.cos(arg[m])])
        loc.append(np.linalg.lstsq(z/err[m,None],v[m]/err[m],rcond=None)[0])
    mu,ss,cc=np.array(loc).T
    start=np.r_[np.mean(np.hypot(ss,cc)),np.full(nz,np.mean(mu)),np.arctan2(cc,ss)]
    def fun(z):
        return (z[1+zero]+z[0]*a*np.sin(arg+z[1+nz+group])-v)/err
    def jac(z):
        phase=arg+z[1+nz+group]
        return np.column_stack([a*np.sin(phase),np.eye(nz)[zero],
              np.eye(ng)[group]*(z[0]*a*np.cos(phase))[:,None]])/err[:,None]
    sol=least_squares(fun,start,jac=jac,ftol=1.e-12,gtol=1.e-12,xtol=1.e-12)
    if model=="zeros":
        # Eliminate every night's intercept by weighted centering of both
        # sine columns and the data. Retain the old stopping point for audit.
        xy=np.column_stack([v,a*np.sin(arg),a*np.cos(arg)])
        means=np.array([np.average(xy[zero==j],axis=0,weights=err[zero==j]**-2)
                        for j in range(nz)])
        b=(xy-means[zero])/err[:,None]
        u=np.linalg.solve(b[:,1:].T@b[:,1:],b[:,1:].T@b[:,0])
        exact=np.r_[np.linalg.norm(u),means[:,0]-means[:,1:]@u,np.arctan2(u[1],u[0])]
        if trace is not None:
            trace["old_max_difference"]=max(trace["old_max_difference"],
                                              float(abs(abs(sol.x[0])-exact[0])))
        sol=least_squares(fun,exact,jac=jac,ftol=1.e-12,gtol=1.e-12,xtol=1.e-12)
    if not sol.success:
        raise ArithmeticError(sol.message)
    w=abs(sol.x[0])
    if ng==1:
        X=np.column_stack([np.eye(nz)[zero],design(t,p,h)[:,1:]])
        independent=np.linalg.lstsq(X/err[:,None],v/err,rcond=None)[0]
        if trace is not None:
            trace["max_linear_difference"]=max(trace["max_linear_difference"],
                        float(abs(w-np.linalg.norm(independent[-2:]))))
        if abs(w-np.linalg.norm(independent[-2:]))>1.e-5:
            raise ArithmeticError("inconsistent linear amplitude")
    dof=len(t)-len(start)
    chi=float(sol.fun@sol.fun)
    sd=np.sqrt(np.linalg.inv(sol.jac.T@sol.jac)[0,0])
    return dict(amplitude=float(w),formal=float(sd),scatter=float(sd*np.sqrt(max(1,chi/dof))),
                chi2=chi,dof=dof,uncorrected=float(w*a),twice=float(w/a),
                velocity_zero=sol.x[1:nz+1].tolist(),phase=sol.x[1+nz:].tolist(),
                data_minus_model=(-sol.fun*err).tolist())


def weights(model,p,name,trace=None):
    def discrepancy(j):
        z=fit(T,V,np.hypot(ERR,j),DAY,p,model,trace=trace)
        return z["chi2"]-z["dof"]
    if name=="equal":
        return np.full_like(ERR,31),None
    j=0 if name=="quoted" else 15
    if name=="estimated":
        j=brentq(discrepancy,0,5000) if discrepancy(0)>0 else 0.
    return np.hypot(ERR,j),j


def fixed(sd,w):
    # At fixed positive radius w, eliminate the velocity zero analytically.
    X=design(T,PERIODS["photo"])[:,1:]
    def objective(t):
        resid=V-w*(X[:,0]*np.cos(t)+X[:,1]*np.sin(t))
        resid-=np.average(resid,weights=sd**-2)
        return float(np.sum((resid/sd)**2))
    t=np.linspace(0,2*np.pi,129)[:-1]
    vals=np.array([objective(u) for u in t])
    extrema=t[(vals<=np.roll(vals,1))&(vals<=np.roll(vals,-1))]
    return min(float(minimize_scalar(objective,bounds=(q-.05,q+.05),method="bounded",
                                      options={"xatol":1.e-13}).fun) for q in extrema)


def runfit(model,clock,weight):
    p=PERIODS[clock]
    trace=dict(old_max_difference=0.,max_linear_difference=0.)
    sd,j=weights(model,p,weight,trace)
    def sub(mask):
        return fit(T[mask],V[mask],sd[mask],DAY[mask],p,model,trace=trace)
    full=sub(slice(None))
    out=dict(jitter=j,full=full,
             deleted_nights=[sub(DAY!=d)["amplitude"] for d in np.unique(DAY)])
    if clock=="photo":
        out["deleted_rows"]=[sub(np.arange(len(T))!=i)["amplitude"] for i in range(len(T))]
        if model=="common":
            speeds=[616.89999,621.89999,626.9,627.70,627.9,628.15,629.49999]
            out["fixed"]={str(v):fixed(sd,v)-full["chi2"] for v in speeds}
    return {**out,**trace}


def resample(weight,noise,chunk):
    p=PERIODS["photo"]
    sd,_=weights("common",p,weight)
    X=design(T,p)
    op=np.linalg.pinv(X/sd[:,None])/sd[None,:]
    estimate=op@V
    pred=X@estimate
    rng=np.random.default_rng([652019,WEIGHTS.index(weight),SAMPLERS.index(noise),chunk])
    if noise=="gaussian":
        noise_array=rng.normal(size=(1000,len(T)))*sd
    else:
        residual=(V-pred)/np.sqrt(1-np.diag(X@op))
        index=(np.arange(len(T)) if noise=="exposure" else
               np.floor((T-T[0])*86400/p+(.5 if noise=="shifted" else 0)))
        _,groups=np.unique(index,return_inverse=True)
        noise_array=residual*rng.choice([-1.,1.],size=(1000,groups.max()+1))[:,groups]
    beta=estimate+noise_array@op.T
    return np.hypot(beta[:,1],beta[:,2]).tolist()


def controls():
    log=io.StringIO()
    run=unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromName(
         __package__+".test_spectroscopy"))
    if not run.wasSuccessful():
        raise ValueError(log.getvalue()[-1800:])
    protect=survey.controls()
    if protect["differences"]:
        raise ArithmeticError("original preparations changed")
    return dict(tests=run.testsRun,old_tests=protect["tests"],differences=protect["differences"],
                periods=PERIODS,gates=gates(),archived=ARCHIVE["later_90s"]["fit"]["amplitude"])


def score():
    def replacement(p):
        return p.get("model")=="zeros" and (p["clock"],p["weight"]) in REPAIR
    packets,ids=parents(("j0651-rv-controls","j0651-rv-fits","j0651-rv-resample"),replacement)
    checked,fits,sims={},{},{}
    for params,files in packets:
        rec=files["reading.json"]
        if rec["sources"]!=(SOURCE if replacement(params) else OLD) or rec["parameters"]!=params:
            raise ValueError("unexpected parent source")
        dest,grid=(fits,FITS) if "model" in params else ((sims,SIMS) if params else (checked,{}))
        key=tuple(params[k] for k in grid)
        if key in dest or set(params)!=set(grid):
            raise ValueError("duplicate or mislabelled row")
        dest[key]=rec
    for rows,grid in ((fits,FITS),(sims,SIMS),(checked,{})):
        if set(rows)!=set(product(*grid.values())):
            raise ValueError("incomplete parameter grid")
    log=io.StringIO()
    run=unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromName(
         __package__+".test_spectroscopy"))
    if not run.wasSuccessful():
        raise ValueError(log.getvalue()[-1800:])
    out={}
    for weight in SIMS["weight"]:
        for noise in SAMPLERS:
            data=np.array([sims[weight,noise,ch]["row"] for ch in SIMS["chunk"]])
            if data.shape!=(10,1000) or not np.isfinite(data).all():
                raise ArithmeticError("incomplete resampling")
            def describe(v):
                return dict(quantile=np.percentile(v,[2.5,15.9,50.,84.1,97.5]).tolist(),
                            sd=float(np.std(v,ddof=1)),above=float(np.mean(v>=628.15)))
            out[weight+"/"+noise]=dict(full=describe(data.ravel()),half=describe(data[:5].ravel()))
    return dict(inputs=ids,sources=SOURCE,old=OLD,rechecked=run.testsRun,
                controls=checked[()]["row"],resamples=out,
                fits={"/".join(v):q["row"] for v,q in fits.items()})


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    else:
        grid,fn={"controls":({},controls),"fits":(FITS,runfit),"resample":(SIMS,resample)}[action]
        params={k:(int(v) if k=="chunk" else v) for k,v in zip(grid,args,strict=True)}
        evidence("reading",dict(parameters=params,sources=SOURCE,row=fn(**params)))
    verdict("diagnostic")
