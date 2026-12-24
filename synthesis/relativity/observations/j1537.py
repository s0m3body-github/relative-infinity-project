"""Two mass calibrations on a single moving J1537 orbit, using VLBI separately."""
from functools import lru_cache
import json
import sys
import unittest
import numpy as np
from rip_queue.science import evidence,verdict
from rip_queue.progress import report
from . import calibration, galactic as g
from ..action import epochs,radial
from ..double import orbit as o,study
from ..motion.rotation import SHEAR

# Period in days, x in light-seconds, eccentricity, deg/yr, microseconds, sine.
CENTRE=np.array([.420737298879,3.7294636,.27367752,1.7557950,2070.8,.9772])
ERR=np.array([2.e-12,6.e-7,7.e-8,1.9e-6,.5,.0016])
LAWS=(*radial.LAWS,"first")
ANCHORS=("clock","shape")
NU=26.38213277689397
NUDOT=-1.686097e-15
N=16384
# Projected spin alternatives are sensitivities. The nominal DD inversion uses
# the timing elements as reported, with no assigned companion or pulsar drag.
GEOMETRIES={"nominal":None,**{f"{d}-{p}":(d,p) for d in (27,153) for p in (0,90,180)}}
OBS={"gamma":(2070.8,.5,.5),"shape":(.9772,.0016,.0016),"range":(6.6,.2,.2),
     "spin":(.59,.08,.12),"mark_iv":(.48,.07,.09),"decay":(-136.6,.3,.3)}
CALIBRATIONS=("paired","direct","pmpar","random")
FIELDS=(*g.MODELS,"revised","historical")


@lru_cache(None)
def catalog():
    return json.loads((g.DATA/"j1537-forces.json").read_text())


def external(astrometry):
    mux,muy,px=astrometry.T
    tab=catalog()
    if np.any((px<1/tab["kpc"][-1])|(px>1/tab["kpc"][0])):
        raise ValueError("outside Galactic grid")
    d=1/px
    shk=(mux*mux+muy*muy)*(np.pi/(180*3600000*g.YR))**2*d*g.KPC*g.P/g.C*1.e15
    results={k:shk+np.interp(d,tab["kpc"],m["projection"]) for k,m in tab["fields"].items()}
    # Fixed published offsets are diagnostics at the publication's distance.
    return dict(results,shk=shk,revised=shk-5.1,historical=shk-1.9)


def orbit(v,inertia,name,anchor,geometry):
    pb,x0,e0,adv,gamma,shape=v
    n=2*np.pi/(pb*86400)
    k=adv/(n*o.YEAR_DEG)
    D=1-e0**2
    beta=np.sqrt(k*D/3)
    eps=0.
    orient=GEOMETRIES[geometry]
    for _ in range(10):
        e=e0/(1+eps)
        x=x0/(1+eps)
        D=1-e**2
        if anchor=="clock":
            b=(np.sqrt(1+4*gamma*1.e-6*n/(e*beta**2))-1)/2
            si=n*x*(1+radial.mass_coefficient(1-b)*beta**2)/(beta*b)
        else:
            si=shape
            b=n*x/(beta*si)
            for _ in range(3):
                b=n*x*(1+radial.mass_coefficient(1-b)*beta**2)/(beta*si)
        a=1-b
        eta=a*b
        t=beta**3/n
        I=inertia(t*a/o.SUN)
        omega=n*beta**2*b*(4*a+3*b)/(2*D)
        drag=0.
        if orient is not None:
            delta,phase=np.radians(orient)
            ci=np.sqrt(1-si**2)*(1 if orient[0]<90 else -1)
            cd=np.cos(delta)
            cl=cd*ci-np.sin(delta)*si*np.cos(phase)
            eps=-(cl*ci-cd)/(si**2*(1-cl**2)*NU*pb*86400*np.sqrt(D))
            J=eta*t**2*float(o.C**5)*np.sqrt(D)/(o.G*beta)
            drag=omega/n*2*np.pi*NU*I*1.e38/J*((1-3*si**2)*cd-ci*cl)/si**2
        two=0. if name=="first" else radial.second(a,e,name)*beta**4
        beta=np.sqrt((k-two-drag)*D/3)
    xp=beta*b*si/n/(1+radial.mass_coefficient(a)*beta**2)*(1+eps)
    np.testing.assert_allclose(xp,x0,rtol=0.,atol=2.e-11)
    np.testing.assert_allclose((3*beta**2/D+two+drag)*n*o.YEAR_DEG,adv,rtol=0.,atol=1.e-10)
    quad=-192*np.pi*SHEAR*beta**5*eta*(1+73*e**2/24+37*e**4/96)/D**3.5*1.e15
    potential=e/n*beta**2*b*1.e6
    spin=omega*o.YEAR_DEG
    loss=-2*pb*86400*(2*np.pi)**2*NU*NUDOT*I*1e38*o.G/(t*float(o.C**5))*1.e15
    return dict(mass_a=t*a/o.SUN,mass_b=t*b/o.SUN,shape=si,range=t*b*1.e6,
                gamma=potential*(1+b),potential=potential,motion=potential*b,
                spin=spin,mark_iv=spin,quad=quad,loss=loss,
                precession_without_current=spin*3*b/(4*a+3*b),
                precession_without_transport=spin*4*a/(4*a+3*b))


def decay(q,offset):
    # The same apparent acceleration affects spin and orbital periods.
    intrinsic=q["quad"]+q["loss"]*(1+NU*offset*1.e-15/(g.P*NUDOT))
    return intrinsic+offset


def trial_data(n):
    rng=np.random.default_rng(15371155)
    mu,cov,half,_=calibration.direct()
    rand,rcov,_,_=calibration.direct(".preliminary")
    z=rng.standard_normal((n,3))
    paired,lost=calibration.resample(n,57964)
    def draw(centre,matrix):
        return centre[2:]+z@np.linalg.cholesky(matrix[2:,2:]).T
    trials=dict(paired=paired,direct=draw(mu,cov),pmpar=draw(mu,half),random=draw(rand,rcov))
    stats={}
    data={}
    for key,u in trials.items():
        valid=(u[:,2]>=1/2.25)&(u[:,2]<=1/.25)
        stats[key]=dict(singular=lost if key=="paired" else 0,nonpositive=int(sum(u[:,2]<=0)),
                        outside=int(sum(~valid)),used=int(sum(valid)))
        data[key]=(valid,external(u[valid]))
    v=CENTRE[:,None]+ERR[:,None]*rng.standard_normal((6,n))
    return v,data,stats


def score(y,key):
    # Prediction intervals and measurement errors are kept separately.
    lo,mid,hi=np.quantile(y,[.16,.5,.84])
    obs,minus,plus=OBS[key]
    pred_err=mid-lo if mid>obs else hi-mid
    z=(mid-obs)/np.hypot(pred_err,plus if mid>obs else minus)
    return [float(a) for a in (mid,lo,hi,z)]


def trial(law,shape,radius,n=N):
    inertia,err=epochs.stellar_table(law,shape,radius)
    samples,data,stats=trial_data(n)
    out={}
    for i,name in enumerate(LAWS):
        for anchor in ANCHORS:
            tag=f"{name}/{anchor}"
            q=orbit(samples,inertia,name,anchor,"nominal")
            centre=orbit(CENTRE[:,None],inertia,name,anchor,"nominal")
            check="shape" if anchor=="clock" else "gamma"
            scores={k:score(q[k],k) for k in (check,"range","spin","mark_iv")}
            dec={}
            for cal,(mask,corrections) in data.items():
                short={k:q[k][:len(mask)][mask] for k in ("quad","loss")}
                dec[cal]={k:score(decay(short,corrections[k]),"decay") for k in FIELDS}
            variants={}
            for geo in GEOMETRIES:
                values=orbit(CENTRE[:,None],inertia,name,anchor,geo)
                variants[geo]={k:float(values[k][0]) for k in (check,"range","spin","quad","loss")}
            out[tag]=dict(central={k:float(a[0]) for k,a in centre.items()},
                          scores=scores,decay=dec,geometry=variants)
        report(10+i,14,"predict independent pulse and astrometric readings")
    return dict(star=[law,shape,radius],n=n,inertia_error=err,models=out,counts=stats)


def reduce(packets):
    todo=set(study.GRID)
    cells={}
    for p,files in packets:
        a=files["binary.json"]
        key=(p["law"],p["shape"],p["radius"])
        if key not in todo or tuple(a["star"])!=key or a["n"]!=N:
            raise ValueError("wrong binary cell")
        todo.remove(key)
        cells[key]=a
    if todo:raise ValueError("missing binary cell")
    example=cells[("stress","smooth",120)]
    if any(v["counts"]!=example["counts"] for v in cells.values()):
        raise ValueError("changed resampling")
    results={}
    for name in LAWS:
        for anchor in ANCHORS:
            tag=f"{name}/{anchor}"
            group=[cells[key]["models"][tag] for key in study.GRID]
            def span(values):
                return [min(values),max(values)]
            scores={k:span([a["scores"][k][-1] for a in group]) for k in group[0]["scores"]}
            stable=[]
            dec={}
            for a in group:
                stable.append(all(abs(a["scores"][k][-1])<=2 for k in scores if k!="mark_iv")
                              and all(abs(a["decay"]["paired"][f][-1])<=2 for f in g.MODELS))
            for cal in CALIBRATIONS:
                for f in FIELDS:
                    z=[a["decay"][cal][f][-1] for a in group]
                    dec[f"{cal}/{f}"]=dict(z=span(z),within=sum(abs(y)<=2 for y in z))
            geometry={k:span([v[k] for a in group for v in a["geometry"].values()])
                      for k in group[0]["geometry"]["nominal"]}
            results[tag]=dict(scores=scores,decay=dec,geometry=geometry,
                              all_four_fields=[k for k,ok in zip(study.GRID,stable) if ok])
    return dict(example=example,ranges=results,order=["median","p16","p84","signed_residual"],
                max_inertia_error=max(a["inertia_error"] for a in cells.values()))


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("j1537-transfer")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_j1537
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_j1537)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("binary controls")
        evidence("binary",trial(sys.argv[2],sys.argv[3],int(sys.argv[4])))
    verdict("diagnostic")
