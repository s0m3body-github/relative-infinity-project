"""Two antipodal magnetic poles viewed through one precessing orbit."""
import csv
import sys
import unittest
import numpy as np
from scipy.optimize import least_squares
from rip_queue.science import evidence,verdict
from .verify import DATA
from ..action import radial
from ..double import orbit as o

# Table 2 conditional branches, preserving the fitted companion mass fraction.
TIMING={"fixed":(1.297,44.8,.0852989),"drift":(1.19,50.,.0852985)}
TREATMENTS=("printed","floor","equal")
NFOLD=53


def inputs():
    with (DATA/"j1906-angles.csv").open() as f:
        rows=list(csv.reader(f))[1:]
    return (np.array([float(r[0]) for r in rows]),np.array([r[1] for r in rows]),
            np.array([[float(a) if a else np.nan for a in r[2:]] for r in rows]))


def motion(branch,law):
    mc,_,ecc=TIMING[branch]
    b=mc/2.6133
    a=1-b
    n=2*np.pi/(.16599304521*86400)
    D=1-ecc**2
    k=7.5841/(n*o.YEAR_DEG)
    coeff=radial.second(a,ecc,law)
    speed2=k*D/3
    for _ in range(6):
        speed2=(k-coeff*speed2**2)*D/3
    return n*o.YEAR_DEG*speed2*b*(4*a+3*b)/(2*D)


def view(mjd,angles,inc,rate):
    alpha,delta,phase=angles
    i,d=np.deg2rad([inc,delta])
    phi=np.deg2rad(phase+rate*(mjd-53571)/365.25)
    z=np.rad2deg(np.arccos(np.clip(-np.cos(i)*np.cos(d)+np.sin(i)*np.sin(d)*np.cos(phi),-1,1)))
    return np.column_stack((z-alpha,z+alpha-180))


def bound(x):
    # For any epoch with two readings, B=beta_IP-beta_MP=2 alpha-180.
    # A common B exists iff every lower endpoint is below every upper endpoint.
    k=np.flatnonzero(np.isfinite(x[:,0]))
    b=x[k,3]-x[k,0]
    down=x[k,4]+x[k,2]
    up=x[k,5]+x[k,1]
    s=(b[:,None]-b[None,:])/(down[:,None]+up[None,:])
    a,c=np.unravel_index(s.argmax(),s.shape)
    low=b-2*down
    high=b+2*up
    return dict(required_scale=float(s[a,c]),two_errors=bool(low.max()<=high.min()),
                active=[int(k[a]),int(k[c])],span=[float(low.max()),float(high.min())],
                endpoints=[int(k[low.argmax()]),int(k[high.argmin()])])


def partition(index,dates,backend):
    if index<3:return dates<(55100,56500,57000)[index]
    if index<6:return backend!=("BON","ASP","PUPPI")[index-3]
    return np.arange(len(dates))!=index-6


def packet(index,mode):
    dates,backend,x=inputs()
    train=partition(index,dates,backend)
    y=x[:,[0,3]]
    lo=x[:,[1,4]]
    hi=x[:,[2,5]]
    # Table S2 rounds one positive uncertainty to 0.0 degrees.
    hi=np.where(hi==0,.05,hi)
    if mode=="floor":lo,hi=np.maximum(lo,.1),np.maximum(hi,.1)
    if mode=="equal":lo,hi=np.ones_like(y),np.ones_like(y)
    def errors(pred):
        return (pred-y)/np.where(pred>y,hi,lo)
    def result(pred,pars):
        z=errors(pred)
        held=~train
        def masked(a):
            return [[None if np.isnan(v) else float(v) for v in r] for r in a]
        return dict(parameters=list(map(float,pars)),predicted=pred[held].tolist(),
                    diff=masked((pred-y)[held]),scaled=masked(z[held]),
                    train_loss=float(np.nansum(z[train]**2)),test_loss=float(np.nansum(z[held]**2)),
                    square=float(np.nansum((pred-y)[held]**2)),count=int(np.isfinite(y[held]).sum()))
    models={}
    settings={f"{b}/{law}":(TIMING[b][1],motion(b,law)) for b in TIMING for law in ("alternate","reference")}
    # Sensitivity with independently fitted precession and timing angle held fixed.
    for branch in TIMING:
        settings[branch+"/free_rate"]=(TIMING[branch][1],None)
    for name,(inc,rate) in settings.items():
        def predict(p):
            return view(dates,p[:3],inc,rate if rate is not None else p[3])
        def objective(p):
            return errors(predict(p))[train][np.isfinite(y[train])]
        starts=[(100.,d,f) for d,f in ((65.,230.),(105.,250.),(130.,295.),(50.,315.))]
        if rate is None:starts=[(*a,2.1) for a in starts]
        best=min((least_squares(objective,p,bounds=([0,0,0,0][:len(p)],[180,180,360,6][:len(p)]),
                                max_nfev=450) for p in starts),key=lambda fit:fit.cost)
        item=result(predict(best.x),best.x)
        item.update(inclination=inc,rate=rate if rate is not None else float(best.x[3]),converged=bool(best.success))
        models[name]=item
    for degree in (0,1,2):
        def trend(p):
            z=np.polynomial.polynomial.polyval((dates-56000)/365.25,p[1:])
            return np.column_stack((z-p[0],z+p[0]-180))
        def objective(p):
            return errors(trend(p))[train][np.isfinite(y[train])]
        fit=least_squares(objective,[100.,85.,-1.,0.][:degree+2])
        item=result(trend(fit.x),fit.x)
        item["converged"]=bool(fit.success)
        models[f"degree_{degree}"]=item
    return dict(index=index,mode=mode,held=dates[~train].tolist(),models=models,bound=bound(x))


def reduce(packets):
    todo={(i,t) for i in range(NFOLD) for t in TREATMENTS}
    a={}
    for p,f in packets:
        key=p["fold"],p["weight"]
        d=f["poles.json"]
        if key not in todo or (d["index"],d["mode"])!=key or len(d["models"])!=9:
            raise ValueError("unexpected fold")
        todo.remove(key)
        a[key]=d
    if todo:raise ValueError("incomplete forecast")
    result={}
    dates,backend,x=inputs()
    for t in TREATMENTS:
        def aggregate(name,indices):
            rows=[a[i,t]["models"][name] for i in indices]
            n=sum(r["count"] for r in rows)
            return dict(rms_deg=float(np.sqrt(sum(r["square"] for r in rows)/n)),n=n,
                        loss=sum(r["test_loss"] for r in rows),converged=all(r["converged"] for r in rows))
        summary={}
        for name in a[0,t]["models"]:
            summary[name]={tag:aggregate(name,indices) for tag,indices in (
                ("early",[0]),("before_pole",[1]),("late",[2]),("backend",range(3,6)),("epoch",range(6,NFOLD)))}
            if any(summary[name][tag]["n"]!=76 for tag in ("backend","epoch")):
                raise ValueError("missing observation")
        result[t]=dict(summary=summary,forecasts=[a[i,t] for i in range(NFOLD)])
    return dict(results=result,bound=bound(x),epochs=dates.tolist())


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("j1906-poles")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_poles
        tests=unittest.defaultTestLoader.loadTestsFromModule(test_poles)
        if not unittest.TextTestRunner().run(tests).wasSuccessful():raise ValueError("profile checks")
        evidence("poles",packet(int(sys.argv[1]),sys.argv[2]))
    verdict("diagnostic")
