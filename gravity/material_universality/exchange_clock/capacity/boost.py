"""One kinetic calibration for a finite exchange, Lorentz boosts, and weak gravity."""
import sys
import csv
import unittest
from pathlib import Path
from itertools import product
import numpy as np
from scipy.special import ai_zeros
from scipy.optimize import brentq
from rip_queue.science import evidence,verdict
from synthesis.relativity.parity import clocks
from gravity.quantum_exchange import bridge
from .. import cadence

STAGES=(2,3,4,6,8,12,16,24)
PROFILES=("equal","ramp","front","single")
U=float(cadence.ATOMIC_MASS_SI)
T_UNIT=float(bridge.H)/(2*np.pi*U*clocks.C**2)
LI=7.0160034366-.00054858
NEUTRON=float(bridge.NEUTRON_KG)/U
AL=26.9815385-.00054858
with (cadence.DATA/"composition.csv").open() as f:
    masses={r["sample"]:float(r["atomic_mass_u"]) for r in csv.DictReader(f) if r["sample"].startswith("Rb")}
with (cadence.DATA/"earth_fall.csv").open() as f:
    rb=next(r for r in csv.DictReader(f) if r["pair"]=="Rb85-Rb87")
with (Path(bridge.__file__).with_name("measurements.csv")).open() as f:
    lines=list(csv.DictReader(f))


def weights(n,name):
    x=np.arange(1,n+1,dtype=float)
    if name=="equal":x[:]=1.
    elif name=="front":x=2.**(1-x)
    elif name=="single":x[1:]=0.
    elif name!="ramp":raise ValueError(name)
    return x/x.sum()


def kernel(w):
    # All ordered pairs of cuts in a cycle, including equal cuts.
    f=np.cumsum(w)
    return 1-2*abs(f[:,None]-f)


def delta(a,k):
    # R-1, stable also when R agrees with 1 to machine precision.
    z=a*a
    if abs(a)<.1:
        d=z*(1/6-z*(1/120-z*(1/5040-z*(1/362880-z/39916800))))
    else:d=1-np.sin(a)/a
    return (d-2*np.mean(np.sin(a*k/2)**2))/(1-d)


def angle(x,k):
    if not 0<=x<=.4:raise ValueError("outside kinetic inversion")
    return brentq(lambda a:a-x*(1+delta(a,k)),0.,x*1.001,xtol=1.e-28) if x else 0.


def slope(a,k):
    c=np.mean(np.cos(a*k))
    return (np.cos(a)*c+np.sin(a)*np.mean(k*np.sin(a*k)))/c**2


def band(a,p,w):
    # Carry the exact derivatives of U alongside the ordered SU(2) product.
    z=np.clongdouble
    n=len(w)
    shift=np.exp(-1j*np.longdouble(p)/n)
    u=np.eye(2,dtype=z)
    da=np.zeros_like(u)
    dp=np.zeros_like(u)
    for t in w.astype(np.longdouble):
        s,c=np.sin(t*a),np.cos(t*a)
        gate=np.array([[shift*c,-1j*shift*s],[-1j*shift.conjugate()*s,shift.conjugate()*c]],dtype=z)
        ga=-1j*t*gate[:,::-1]
        gp=(-1j/n)*gate*np.array([[1],[-1]])
        da,dp,u=ga@u+gate@da,gp@u+gate@dp,gate@u
    sn=np.hypot(u[0,0].imag,abs(u[0,1]))
    return np.arctan2(sn,u[0,0].real),-dp[0,0].real/sn,-da[0,0].real/sn


def measured(y,p,sigma,width=2):
    return dict(observed=float(y),predicted=float(p),sigma=float(sigma),z=float((p-y)/sigma),
                **{"pass":bool(abs(p-y)<=width*sigma)})


def eta(h,k):
    a,b=[delta(angle(h*masses[key],k),k) for key in ("Rb85","Rb87")]
    return float((a-b)/(1+(a+b)/2)*1.e12)


def rb_score(p):
    return measured(float(rb["eta"]),p,np.hypot(float(rb["stat"]),float(rb["syst"])),1.96)


def crossing(k):
    bound=rb_score(0)
    upper=bound["observed"]+1.96*bound["sigma"]
    x=brentq(lambda h:eta(h,k)-upper,0.,.0001,xtol=1.e-20)
    return dict(scale=x,seconds=x*T_UNIT,eta=eta(x,k))


def laser(h,w):
    li=clocks.lithium("proper",0)
    b=li["beta"]
    pred=0.
    if h:
        a=angle(h*LI,kernel(w))
        p=brentq(lambda z:float(band(a,z,w)[1])-b,0.,2*a,xtol=1.e-26)
        _,v,t=band(a,p,w)
        pred=float((t/np.sqrt(1-v*v)-1)*1.e9)
        if np.count_nonzero(w)==1:
            np.testing.assert_allclose(pred,-2*np.sin(p/2)**2*1.e9,atol=2.e-6,rtol=1.e-7)
    return measured(li["observed"],pred,li["sigma"])


def neutron(relative):
    roots=-ai_zeros(6)[0]
    scores=[]
    for row in lines:
        g=float(bridge.CORNER_CUBE_G if row["campaign"]=="2021" else bridge.PF2_G)
        unit=(float(bridge.NEUTRON_KG)*g*g/(8*np.pi**2*float(bridge.H)))**(1/3)
        f=unit*(roots[int(row["upper"])-1]-roots[int(row["lower"])-1])
        scores.append(measured(float(row["frequency_Hz"]),f*relative**(2/3),float(row["quoted_sigma_Hz"])))
    return scores


def observations(h,w):
    k=kernel(w)
    result=dict(h=h,seconds=h*T_UNIT,li=laser(h,w),branches={})
    nominal=clocks.run("proper",0,0)["lift"]
    for law in ("phase","inertia","double","none"):
        power=dict(phase=1,inertia=1,double=2,none=0)[law]
        coupled=law=="inertia"
        clock=slope(angle(h*AL,k),k) if coupled else power
        # The meter is treated as an external source calibration. If it shares
        # a constant response with every body the common multiplier cancels.
        response=1 if coupled else power*(1+delta(angle(h*NEUTRON,k),k))
        lift=measured(nominal["observed"],nominal["predicted"]*clock,nominal["sigma"])
        ratio=rb_score(0 if coupled else eta(h,k)) if power else None
        result["branches"][law]=dict(lift=lift,rb=ratio,neutron=neutron(response) if power else None,
                    force_ratio=float(response),clock_ratio=float(clock))
    return result

def trial(n,name):
    w=weights(n,name)
    k=kernel(w)
    threshold=crossing(k)
    x=threshold["scale"]
    # Find the laser boundary independently. Test direction on the sampled grid.
    def lower(h):
        r=laser(h,w)
        return r["predicted"]-r["observed"]+2*r["sigma"]
    y=brentq(lower,0.,.004,xtol=1.e-14)
    scan=np.array([lower(t) for t in np.geomspace(y/10,.004,24)])
    if not np.all(np.diff(scan)<0):raise ValueError("review laser scan")
    energy=[]
    for a in (.002,.01,.05,.1,.25,.4):
        for rapidity in (-1.5,-.4,.4,1.,1.5):
            p=a*np.sinh(rapidity)
            f,v,t=band(a,p,w)
            defect=f-a*np.cosh(rapidity)
            R=1+delta(a,k)
            if R>a/n/np.tan(a/n)+2.e-15:raise ValueError("curvature inequality")
            energy.append(dict(a=a,rapidity=rapidity,shell=float(defect),
                velocity=float(v-np.tanh(rapidity)),clock=float(t/np.sqrt(1-v*v)-1),R=float(R)))
    return dict(n=n,name=name,threshold=threshold,laser_limit_s=y*T_UNIT,boosts=energy,
                samples={label:observations(h,w) for label,h in (("continuum",0.),("rubidium",x),
                    ("inside",.99*x),("outside",1.01*x),("laser",y),("common",.0001))})


def reduce(packets):
    todo=set(product(STAGES,PROFILES))
    summary={}
    entries={}
    for p,f in packets:
        a=f["boost.json"]
        key=p["stages"],p["profile"]
        if key not in todo or key!=(a["n"],a["name"]):raise ValueError("unexpected cycle")
        todo.remove(key)
        tag=f"{key[0]}/{key[1]}"
        entries[tag]=a
        x=a["samples"]
        if not x["inside"]["branches"]["phase"]["rb"]["pass"] or x["outside"]["branches"]["phase"]["rb"]["pass"]:
            raise ValueError("rubidium threshold")
        summary[tag]=dict(rb_s=a["threshold"]["seconds"],li_s=a["laser_limit_s"],
            laser_at_rb=x["rubidium"]["li"]["predicted"],worst=max(abs(z["shell"]) for z in a["boosts"]),
            line_16=x["rubidium"]["branches"]["phase"]["neutron"][-1]["z"])
    if todo:raise ValueError("missing cycles")
    for n in STAGES:
        for name in PROFILES:
            if summary[f"{n}/{name}"]["rb_s"]>summary[f"{n}/equal"]["rb_s"]*1.000001:
                raise ValueError("inspect split")
    return dict(summary=summary,entries=entries)


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("capacity-boost")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_boost
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_boost)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("boost controls")
        evidence("boost",trial(int(sys.argv[1]),sys.argv[2]))
    verdict("diagnostic")
